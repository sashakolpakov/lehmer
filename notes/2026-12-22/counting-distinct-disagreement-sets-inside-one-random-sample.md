# Counting distinct disagreement sets inside one random sample

## A test using only subsets of a prime cycle

Take an $n$-bit prime $p$ and $x$ of order at least $n$. For $W\subseteq[0,n)$ put

~~~math
 a(W)=\#\left\{\sigma\in\{-1,1\}^W:
                       \sum_{i\in W}\sigma_i x^i=0\bmod p\right\},
 \qquad R(V)=\#\{W\subseteq V:a(W)>0\}.
~~~

Thus $R(V)$ counts distinct symmetric differences of pairs of subsets of $V$ with equal sums of powers. A difference is counted once however many pairs produce it. The empty set counts.

Uniform exponential growth of the ordinary binary sums is equivalent to the following assertion.

> There exists a fixed $`0<c<1`$ such that for all sufficiently large $n$, every such $p,x$, and a uniform set $V$ of $\lfloor cn\rfloor$ positions, with probability at least one half we have $`R(V)\le 2^{|V|/2}`$.

The exponent $1/2$ can be replaced by any fixed number strictly between zero and one. Under failure, on **one sequence** and for every fixed $c>0$ up to one, $`\ln R(V)/|V|\to\ln2`$ in probability. The fixed-fraction conclusion alone follows by taking differences from one fixed member of a largest class of equal sums. The result below locates the first scale of this saturation and separates the contributions of different sizes and different signings.

## A coefficient formula

Let $`Y_m`$ be the binary sums on $[0,m)$, $`S=\ln|Y_n|`$, $J=\lfloor\ln(p)/S\rfloor$. Assume

~~~math
             D=1-\frac{\ln |Y_{Jn}|-S}{\ln p}\longrightarrow0.
~~~

By the [last whole block test](a-finite-abel-test-at-the-last-whole-block.md#the-finite-average) such a sequence exists if uniform growth fails. We have $S\to\infty$, $S=o(n)$. No minimization is required. Sample $V$ uniformly with $`|V|=k`$ and suppose

~~~math
         S/k\to\rho,\qquad 0<\rho<\ln2,\qquad u_0=1-e^{-\rho}.
~~~

Write $h(u)=-u\ln u-(1-u)\ln(1-u)$ with $0\ln0=0$. Define

~~~math
 F_\rho(u)=
 \begin{cases}
 u\ln(2/(e^\rho-1)) & 0\le u\le u_0,
 \\ h(u)+u\ln2-\rho & u_0\le u\le 1/2.
 \end{cases}
~~~

For every $0\le u\le1/2$ and $0\le b\le1$ we have

~~~math
 \boxed{\displaystyle
 \lim_{\delta\downarrow0}\lim_{n\to\infty}
   \frac1k\ln\sum_{\substack{W\subseteq V,\ a(W)>0
                           \\ |\,|W|/k-u\,|<\delta}} a(W)^b
       = F_\rho(u)-(1-b)(u\ln2-\rho)_+.}                            \tag{1}
~~~

The limits mean that for each error tolerance and all sufficiently small fixed $\delta>0$, the estimate holds except with probability $\exp(-\Omega(k))$, with constants allowed to depend on the tolerance and window. This counts a window of coefficients. It does not require nonvanishing at each integer size.

At $b=0$, (1) counts the different supports. On the curved part the answer is $`h(u)-(\rho-u\ln2)_+`$. Thus at $u=1/2$, the exponent first reaches $\ln2$ at

~~~math
                             k\sim 2S/\ln2.
~~~

At this size $R(V)=2^{k-o(k)}$ in probability. For $`\ln2/2<\rho<\ln2`$ the exponent for the total $R(V)$ is bounded strictly below $\ln2$, since (1) handles a fixed central window and the binomial bound handles its complement.

## The two generating functions

For $v>0$ and $0\le t\le1$ put

~~~math
        Z_t(V,v)=\sum_{W\subseteq V}a(W)^{1+t}v^{|W|}.
~~~

The following upper estimate works at every fixed $`0<\rho<\infty`$. For every $\epsilon>0$ outside probability $`\exp(-\Omega_\epsilon(k))`$,

~~~math
 \begin{aligned}
  k^{-1}\ln Z_t(V,v)&\le P_t(v)+\epsilon,
  \\ P_t(v)&=\max\{0,\ \ln(1+2v)-\rho,
                    \ \ln(1+2^{1+t}v)-(1+t)\rho\}.
 \end{aligned}                                                       \tag{2}
~~~

At $t=0$ and $v\le1/2$ there is a matching lower bound on every sample. Choose $`p_0`$ with $`p_0(1-p_0)/(1-2p_0(1-p_0))=v`$. Two independent $`p_0`$-biased binary words agree in sum with probability $`(1+2v)^{-k}Z_0(V,v)`$. This probability is at least $e^{-S}$ by Cauchy–Schwarz, and the empty summand gives one in $`Z_0`$.

For $\rho\ge\ln2$ the upper bound at $v=1/2$ gives $`Z_0(V,1/2)=e^{o(k)}`$ in probability. Hence at most $2^{(1/2+\delta)k}e^{o(k)}$ sets up to size $(1/2+\delta)k$ admit a signing. The binomial tail handles the larger sizes, proving the remaining strict inequality for $R(V)$.

This also excludes saturation when $k=o(S)$ and $k\to\infty$. For $K\sim S/\ln2$, the upper bound gives $`\mathbb E\ln Z_0(V_K,1/2)=o(K)`$ for a uniform $K$-set $`V_K`$, by boundedness after division by $K$. Split it randomly into $\lfloor K/k\rfloor$ uniform $k$-sets and a remainder. The product of the corresponding polynomials at $1/2$ is bounded by the original value by joining signed supports. Hence $`\mathbb E\ln Z_0(V,1/2)=o(k)`$, and the same tail argument applies.

## Tauberian inversion and the number of signings

First let $`u_0<u<1/2`$ and take $v=u/(2(1-u))$. Here

~~~math
 P_0(v)>0,\qquad
 \frac{dP_0(v)}{d\ln v}=u,\qquad
 P_0(v)-u\ln v=h(u)+u\ln2-\rho .
~~~

Give $W$ probability $`a(W)v^{|W|}/Z_0(V,v)`$. Except on exponentially few samples, the probability of $`|\,|W|/k-u\,|\ge\delta`$ is exponentially small. Indeed choose small fixed $z>0$ and use (2) at $ve^{\pm z}$ with the lower bound at $v$. Both upper exponents $`P_0(ve^{\pm z})-P_0(v)\mp zu-z\delta`$ are negative. One can also take $u=v=1/2$ since (2) is an upper bound beyond $1/2$.

The same argument for the number of signings uses

~~~math
 \left.\frac{d}{dt}P_t(v)\right|_{t=0+}=(u\ln2-\rho)_+=:m.
~~~

For any $\eta>0$, take a fixed small $t>0$. Since the conditional expectation of $a(W)^t$ is $`Z_t/Z_0`$, (2) bounds the probability of $\ln a(W)>(m+\eta)k$ by $`e^{-\Omega_\eta(k)}`$ except on exponentially few samples. Most of the weight therefore comes from the window and from sets with $a(W)^{1-b}\le e^{(1-b)(m+\eta)k}$. Removing the weight $`v^{|W|}`$ costs a window error of at most $`k\delta|\ln v|`$ in the logarithm. This proves the lower bound of (1) on this range.

For the reverse bound use $`Z_0`$ at the same $v$ to bound the sum of $a(W)$ in the window. The number of terms is at most both that sum and $`e^{k(h(u)+o_\delta(1)+o(1))}`$. Interpolating these estimates by Hölder gives (1). When $m>0$, the same binomial bound shows that the conditional probability of $`\ln a(W)<(m-\eta)k`$ is exponentially small by first taking the window sufficiently narrow.

For $`0<u\le u_0`$ use (2) at $`v_0=(e^\rho-1)/2`$ to get the upper bound $`-u\ln v_0`$. Here $`u\ln2<\rho`$. For the lower bound choose $`u_0<u'<1/2`$ close enough to $`u_0`$ that $`u'\ln2<\rho`$. Keep the first $\lfloor un/u'\rfloor$ positions of the ambient interval. With exponentially high probability their share of $V$ is arbitrarily close to $u/u'$ by the hypergeometric tail estimate. Given this sample size the retained sample is uniform. The same bounds (2) and the lower bound for $`Z_0`$ apply on that interval, with $S$ scaled by its length fraction, as justified below. Thus the ratio of the scaled $S$ to the retained size can be kept arbitrarily close to $\rho$. Uniformity in a sufficiently small fixed neighborhood follows by taking subsequences of the ratios, since $`u'>u_0`$ is strict and the estimates are continuous there.

Apply the curved-part lower bound to this prefix sample with center $u'$ and a sufficiently small window. Extend its supports by zero. The resulting lower exponent can be taken arbitrarily close to

~~~math
          \frac{u}{u'}(h(u')+u'\ln2-\rho)
              \ \longrightarrow\ -u\ln v_0
                 \quad\text{as }u'\downarrow u_0 .
~~~

The empty support gives the lower bound at zero. This prefix argument supplies the coefficients missed by differentiation at the corner.

## Two entropy charges on the same sample

We prove (2) also for a prefix of length $N$ with $N/n$ bounded below, using $M=NS/n$ in place of $S$ and $M/k\to\rho$.

Use the ring $\mathcal O$ of the [integral reading estimates (4)–(5)](the-critical-sample-size-after-the-last-whole-block.md#how-many-integral-readings-can-meet-one-residue) and write $\alpha$ for the image of the variable. On this interval, bounded digits have at most $e^{M+o(M)}$ integral readings, and each modular value has at most $e^{o(M)}$ such readings. This proves the needed prefix support bound in the lower bound for $`Z_0`$. The same note establishes the independent probe input in this ring at rate $\sigma=\ln M(G)\sim S/n$ for its polynomial $G$, so $N\sigma\sim M$. Here $M(G)$ denotes Mahler measure.

Fix $`0<z<1`$, set $`U=\sum_{|V|=k}Z_t(V,v)^z`$, and perform the following experiment.

1. Draw $V$ proportionally to $`Z_t(V,v)^z`$, and give it a uniform ordering.
2. Given $V$, draw $W$ with probabilities proportional to $`a(W)^{1+t}v^{|W|}`$.
3. On $W$ take two independent uniform zero signings. Extend them by zeros on $V\setminus W$.

Write $`L_0`$ for the ordered position list, $`L_1`$ for that list with its first signs, and $`L_2`$ for the full word of letters $(i,b,c)$. The pairs are either $(0,0)$ or in $`\{-1,1\}^2`$. The first signs specify $W$. With entropy in nats we have the exact identity

~~~math
 \ln(k!U)=(1-z)\mathsf H(L_0)+z(1-t)\mathsf H(L_1)
       +zt\mathsf H(L_2)+z\ln(v)\mathbb E |W| .                       \tag{3}
~~~

Indeed the second signing contributes $\mathbb E\ln a(W)$ conditionally on the first, and expanding the entropy of the support choice cancels both signing terms.

Use the [short exchangeable block estimate (6)–(7)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber) on the full letters. We detail its use for two projections. Since $`1\le Z_t\le (1+2^{1+t}v)^k`$ and $k=o(N)$, the entropy of $`L_0`$ is at least $k\ln N-O(k)$. The conditional next-letter entropies of $`L_2`$ are nonincreasing, and between $\ln N-O(1)$ and $\ln N+\ln5$ through half the word. Choose a short prefix $A$ and a following block as in that estimate, so the entropy drop across the block is arbitrarily small and the prefix is arbitrarily short compared with the block. Write $\pi$ for the law of the next letter given $A$, and $`\pi_j`$ for its projection recording the position and the first $j$ signs.

Mark full letters of mass at least $\lambda/N$ in $\pi$ for a small fixed $\lambda>0$. For $j=1,2$ let $`d_{ij}`$ be the rational rank of the vectors of their first $j$ signs at site $i$. Put $`d_{i0}=0`$. For any prescribed small $\xi>0$ the block parameters can be chosen to give

~~~math
 \mathsf H(L_j)\le k\mathbb E\mathsf H(\pi_j)
                  -\sigma\mathbb E\sum_{i\lt N}d_{ij}
                  +\xi k+o(k),\qquad j=0,1,2.                       \tag{4}
~~~

First reveal the **full** prefix for each bound. Its extra cost over the corresponding number of one-letter entropies is $`O(|A|)`$, since each projected entropy in expectation is at least $\ln N-O(1)$. Given $A$, the block and the suffix each determine the modular sum of the projected block, because the total is zero. Hence their mutual information pays its entropy. For the integral sum the extra uncertainty is $o(k)$ by the reading bound above, for both coordinates together. The integral block entropy is $O(k)$ by the same support estimate.

For its lower bound apply the [independent probe comparison (4)–(9)](../2026-12-20/transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) to the same full letter law, assigning letter value $b\alpha^i$ or $(b,c)\alpha^i$. The next-letter entropy drop is a property of the full letters, independent of which values are assigned. Each marked direction has a full representative of mass at least $\lambda/N$. The [direction estimate (3)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes) charges $\sigma$ times the rank of those vectors at each site, with arbitrarily small error on scale $M$. Both lists use dimensions at most two. As in the proof of (7) there, first fix the probe accuracy and its constants on a further subsequence, then a small enough entropy drop at the fixed cutoff, and finally the probe intensities. This proves (4) on a further subsequence of every subsequence, which suffices.

## Optimizing a letter

Put $`r_i=(1-t)d_{i1}+td_{i2}`$. For a fixed site, the charge and the effective number of choices $`B_i`$ satisfy

~~~math
 \begin{array}{c|c|c}
 d_{i2}&r_i&B_i\\ \hline
 0&0&1
 \\ 1&1&1+2v
 \\ 2&1+t&1+2^{1+t}v
 \end{array}
~~~

Indeed among marked letters at rank one the first sign determines the second, since all nonzero pairs lie on one diagonal. At rank two the second sign costs at most $\ln2$ when the first is nonzero, multiplied by $t$ in the entropy expression. If the nonzero probability is $l$, the remaining digit and weight contribution is at most $h(l)+l\ln(2v)$ for rank one, or $h(l)+l\ln(2^{1+t}v)$ for rank two. Maximizing gives $`\ln B_i`$. Unmarked letters have total mass at most $5\lambda$. Revealing their indicator costs at most $h(5\lambda)$ for small $\lambda$, and their other contributions are $`O_v(\lambda)`$ on average.

By exchangeability the expected fraction of nonzero sites in (3) equals the expected nonzero probability under $\pi$. Thus the combined one-letter entropy and weight is bounded by

~~~math
 \mathsf H(\pi_0)+z\sum_i\pi_0(i)\ln B_i+O_v(\lambda\ln(1/\lambda))
 \le \ln\sum_i B_i^z+O_v(\lambda\ln(1/\lambda)).
~~~

Since $`B_i`$ are bounded at fixed $v$, the last logarithm is
$`\ln N+(z/N)\sum_i\ln B_i+O_v(z^2)`$. Insert this and (4) into (3), using $\ln(k!\binom Nk)=k\ln N+o(k)$. Since $`\ln B_i-\rho r_i\le P_t(v)`$ in all three rows,

~~~math
 k^{-1}\ln\mathbb E_V Z_t(V,v)^z
 \le zP_t(v)+O_v(z^2+\lambda\ln(1/\lambda)+\xi)+o(1).
~~~

Fix $z$ small compared with the desired error, then $\lambda,\xi$ sufficiently small compared with $z$ times the error. Markov's inequality proves (2). The subsequence argument suffices because the resulting exponential saving depends just on $z$ and the desired error.

## A test that keeps only small multiplicities

The following statistic removes the effect of large multiplicities on **both** sides of a disagreement. Put

~~~math
 N(U)=\max_y\#\{A\subseteq U:\textstyle\sum_{i\in A}x^i=y\},
 \quad \mathcal D(F)=\{A\mathbin{\triangle}A':A,A'\in F\},
 \quad B(V)=\sum_{W\in\mathcal D(F)}\frac1{N(W)N(V\setminus W)},
~~~

where $F$ is any largest class of subsets of $V$ with equal sum. Break ties by the least residue, for example. At every input

~~~math
             1\le B(V)\le\min\{R(V),N(V)^2,e^{2S}\}.                 \tag{5}
~~~

Indeed $\mathcal D(F)$ contains at least $N(V)$ sets by fixing the first member. Each denominator is at most $N(V)$ by adding the two maximizing sums. Each is also at least $2^k e^{-2S}$ by pigeonholing on both parts.

In the regime $D\to0$, for a uniform sample with $k/S\to\lambda\in(0,\infty)$, in probability and in mean,

~~~math
 \boxed{\displaystyle
   \frac{\ln B(V)}S\longrightarrow
       2\min\{(\lambda\ln2-1)_+,1\}.}                                \tag{6}
~~~

In particular $\ln B(V)/(k\ln2)$ reaches one **only** at $\lambda=2/\ln2$. The ratio tends to zero also when $\lambda\to0$ or $\lambda\to\infty$. At the small end use $\ln N(V)=o(k)$ in mean by the same disjoint grouping argument as for $`Z_0`$, using the [largest atom estimate (3)](the-critical-sample-size-after-the-last-whole-block.md#the-largest-atom-on-every-initial-sample) at $K\sim S/\ln2$. At the large end use (5).

For (6) the same largest atom estimate gives $`\ln N(V)=(k\ln2-S)_++o(k)`$, proving the upper bound and both sides for $\lambda\le1/\ln2$. Above this value choose two independent uniform words from $F$. The [estimate for local patterns (1)](every-local-classifier-in-a-nearly-largest-binary-fiber.md#the-experiment) gives, for their difference $W$ and its complement together,

~~~math
        \ln(N(W)N(V\setminus W))\le (k\ln2-2S)_++o(k)
~~~

with probability tending to one on typical masks. For each given $W$ this product bounds the number of ordered pairs producing it. Indeed twice the first word's sum inside $W$ equals the sum on $W$, and its remaining sum is then fixed. Thus a proportion $1-o(1)$ of the $N(V)^2$ pairs gives a lower bound on $B(V)$ after division by the **square** of the displayed multiplicity bound. This proves (6). All estimates hold simultaneously in the choice of largest class.

Consequently, at $k\sim2S/\ln2$, even after keeping just the $W$ in this **one** class satisfying

~~~math
            N(W)N(V\setminus W)\le 2^{\eta k}
~~~

for any fixed $\eta>0$, the count is $2^{k-o(k)}$ in probability. Indeed the discarded part of $B(V)$ is at most $2^{(1-\eta)k}$. This condition bounds the multiplicity of every sum on either part, including sums unrelated to the original pair.

There is a power series test with no $S$ in its definition. Let

~~~math
 b_k(c)=\sup_{n,p,x:\ k\le cn}\mathbb E_V B(V),
              \qquad \mathcal B_c(z)=\sum_{k\ge1}2^{-k}b_k(c)z^k ,
~~~

where the supremum runs over the eligible inputs and $V$ is uniform of size $k$. Under failure of uniform growth the radius is one for every $`0<c<1`$, by (5) and (6). Under uniform growth the radius tends to two as $c\downarrow0$. Indeed the expectation estimate in the next section, with $k/n$ in place of $c$, gives $`b_k(c)\le\exp(O(ck/\delta))`$, and $`b_k(c)\ge1`$. Thus it suffices to get a radius strictly larger than one for just one $c$. The same dichotomy holds replacing $B(V)$ by the number of retained sets for any fixed $\eta>0$, with one added to secure a lower bound.

## From a sparse sample to a fixed fraction

On the sequence with $D\to0$ take $k$ nearest to $2S/\ln2$. By (1) and boundedness, $\mathbb E\ln R(V)=k\ln2-o(k)$. For disjoint $`V_1,V_2`$,

~~~math
              R(V_1\cup V_2)\ge R(V_1)R(V_2),
~~~

by uniting independently chosen supports, each with one witnessing signing. Split a uniform set of size $m$ into random parts of size $k$ and one smaller remainder. Each full part is marginally uniform. If $m/k\to\infty$, the expected deficit from $m\ln2$ is $o(m)$, so Markov's inequality proves saturation in probability. This includes every fixed fraction in the test.

For the converse suppose $S\ge\epsilon n$. There is a set $I$ of at least $\delta n$ positions whose binary sums are all distinct, where $\delta>0$ depends only on $\epsilon$. Indeed take the lexicographically first representatives of the $`|Y_n|`$ sums. Their projections realize all binary patterns on some $I$ of that size by the Sauer bound, choosing $`\delta<1/2`$ with $`h(\delta)<\epsilon`$. In an equality on $I$ the lexicographically larger pattern could be replaced in its representative, a contradiction.

For a uniform frequency $r$ modulo $p$ write $`c_i=\cos(2\pi r x^i/p)`$. The $2n-1$ sets $`I_j=(I+j)\cap[0,n)`$ for $`|j|<n`$ each have all binary sums distinct and cover every position exactly $`|I|`$ times. For $`0<c<\delta/8`$, set $`a=2c(2n-1)/|I|`$. Orthogonality and convexity give

~~~math
 \begin{aligned}
 \sum_{W\subseteq[0,n)} a(W)c^{|W|}
   &=\mathbb E_r\prod_i(1+2c c_i)
     \le \mathbb E_r\exp(2c\sum_i c_i)
   \\ &\le \frac1{2n-1}\sum_{|j|\lt n}
        \mathbb E_r\exp(a\sum_{i\in I_j}c_i)
     \le \exp(a^2 |I|)\le\exp(16c^2 n/\delta).
 \end{aligned}
~~~

Here $e^w\le(1+w)e^{w^2}$ for $`|w|\le1/2`$, and $`\mathbb E_r\prod_{i\in I_j}(1+a c_i)=1`$ by distinctness. A fixed $W$ belongs to the uniform sample of $\lfloor cn\rfloor$ positions with probability at most $`c^{|W|}`$. Hence the display bounds $\mathbb E R(V)$. Taking $c$ sufficiently small and using Markov gives the desired assertion, even with exponentially small exceptional probability.

This proves the equivalence. The unresolved direction is an unconditional bound away from the full exponent for one fixed positive sampling fraction.
