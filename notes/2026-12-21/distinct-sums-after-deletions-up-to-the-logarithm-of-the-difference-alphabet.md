# Distinct sums after deletions up to the logarithm of the difference alphabet

## A bound at every prime

Let $p$ be an odd $n$-bit prime, $x$ of order at least $n$, and $I$ any $m$ positions among $0,\ldots,n-1$. Put

~~~math
 \gamma=\min\big(\{1/100\}\cup\{\ln M(\theta):
       \theta\text{ a nontorsion algebraic unit},
       \ \deg\theta\le n/20,\ P_\theta(x)=0\bmod p\}\big),
~~~

where $P_\theta$ denotes the minimal polynomial. Take $0<\sigma\le\gamma$ with $\sigma\to0$ and $M=m\sigma\to\infty$. Alternatively work at powers of a nontorsion unit of log measure $\sigma\to0$, with $I$ any $m$ distinct integer positions. Write $y_i$ for the resulting powers.

For fixed integer $B\ge1$ let $D_B(I)$ be the maximum size of a subset on which all the sums with digits $0,\ldots,B$ are distinct. An obstruction is a nonzero relation with coefficients in $[-B,B]\cap\mathbb Z$, called the difference alphabet. We prove

~~~math
       \boxed{\displaystyle D_B(I)\ge (1-o(1))
                          \frac{M}{\ln(2B+1)}.}                     \tag{1}
~~~

In fact on a uniform sample of this size only $o(M)$ deletions are needed with high probability. This improves the factor $1/(2B)$ in the [earlier deletion bound](../2026-12-20/the-longest-collision-on-a-set-of-half-the-critical-weight.md#the-probability-bound). For binary sums the improved factor is $1/\ln3$. Its size relative to $1/\ln2$ will let us [read a whole word at the square while hiding almost every single bit at the original multiplier](#one-sample-with-opposite-behavior-at-the-square).

For example put $I=[0,n)\cap\mathbb Z$ in the prime setting. Write $m_x(n)=D_1(I)$. Uniformly at all eligible inputs,

~~~math
         \boxed{\displaystyle
           m_x(n)\ge\left(\frac{9}{4\ln3}-o(1)\right)
                         n\left(\frac{\ln\ln n}{\ln n}\right)^3.}    \tag{2}
~~~

Indeed the [Dobrowolski bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2) gives $\gamma\ge(9/4-o(1))(\ln\ln n/\ln n)^3$ by eventual monotonicity and positivity through bounded degrees. Take $\sigma$ to be the smaller of $\gamma$ and $(9/4)(\ln\ln n/\ln n)^3$. The coefficient in (2) is $2.048038\ldots$. The desired absolute positive lower bound for $m_x(n)/n$ remains open.

## Enlarge before counting relations

Let $a=2B+1$, and let $V$ be a uniform set of $K=\lfloor M/\ln a\rfloor$ positions in $I$. Write $Z(V)$ for the number of relations supported on $V$ with digits in the difference alphabet, including zero. Translating the digits by $B$ realizes $Z(V)$ as the size of a single fiber for the alphabet $0,\ldots,2B$. Thus for every $\epsilon>0$,

~~~math
               \Pr\{\ln Z(V)>\epsilon M\}\le e^{-c_\epsilon M}       \tag{3}
~~~

at all sufficiently late inputs by the [largest fiber theorem (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass). Here the alphabet bound in that theorem is $2B$. The important choice is to apply it to the entire difference alphabet.

Now take any fixed $0<\delta<1$ and select a uniform $k$-subset $U$ inside $V$, $k=\lfloor(1-\delta)K\rfloor$. Unconditionally $U$ is a uniform $k$-subset of $I$. Every relation on $V$ of support size $s$ survives with probability at most $(k/K)^s$. Outside the event in (3), a union bound shows

~~~math
     \Pr\{\text{a relation on }U\text{ uses at least }uK
                  \text{ sites}\mid V\}
                    \le \exp(\epsilon M-\delta uK)
~~~

for each fixed $u>0$. Choose $\epsilon<\delta u/(2\ln a)$. The maximum support is therefore $o(K)$ in probability with an exponential bound at each fixed positive fraction.

Delete the support of a longest relation in $U$. Any nonzero relation on the remainder could be added to it with disjoint support, a contradiction. Thus the remaining positions have all $(B+1)$-ary sums distinct. On the original $V$ we have used at most $\delta K+1+o(K)$ deletions. Since $\delta$ is arbitrary, for every $\eta>0$,

~~~math
             \Pr\{K-D_B(V)>\eta K\}\le e^{-c_\eta K} .               \tag{4}
~~~

This proves (1). The proof gives small **minimum deletion count** at the endpoint $K$. The stronger assertion about the longest relation was used only at the strictly smaller $k$. Restriction to prefixes proves the deletion bound with error $o(K)$ simultaneously on a random ordering through $K$. Adding or removing $o(K)$ positions also leaves an $o(K)$ deletion bound. By a union bound one can take the same retained set for finitely many readings satisfying the hypotheses at the given size, by deleting the union of their individual deletion sets.

## One sample with opposite behavior at the square

Suppose $\theta$ is a nontorsion unit of degree $d$ with log measure $H\to0$ and $\theta^2$ of the same degree, so $\ln M(\theta^2)=2H$. Use $n$ positions with $M=nH$ and $d\ln(6n)=o(M)$. Write $x=\theta$ or take a reduction $x$ modulo an $n$-bit prime. For any fixed digit bound the partitions at both powers are preserved for large $n$. Indeed a nonzero difference with coefficients bounded by $C$ has log absolute norm at most $d\ln(Cn)+2nH<\ln p$.

Fix $B\ge1$, put $b=B+1$ and choose a uniform sample $V$ of size $k$ with

~~~math
           k/M\longrightarrow\lambda,\qquad
             \frac1{\ln b}<\lambda\le\frac2{\ln(2B+1)} .              \tag{5}
~~~

This interval is nonempty since $(B+1)^2>2B+1$. With probability tending to one the following holds after deleting only $o(k)$ positions from $V$, leaving $A$.

* At $x^2$ every sum on $A$ with digits $0,\ldots,B$ is distinct.
* At $x$ take **any** alphabets of $b$ different integers in $[0,C]$ at each retained site, for a fixed $C\ge B$, chosen after seeing the sample. Let $U_i$ be independent uniform digits on those alphabets and let $Y=\sum_{i\in A}U_i x^i$. Then
  ~~~math
       \mathsf H(Y)=M+o(M),\qquad
       \sum_{i\in A}\mathsf I(U_i;Y)=o(k).                          \tag{6}
  ~~~

The second conclusion is uniform over all deletions of $o(k)$ sites and over all such alphabet choices. In particular, when $B=1$, for ordinary binary digits the average over $i\in A$ of the distance between the subset sum law on $`A\setminus\{i\}`$ and its translate by $x^i$ is $o(1)$. At $x^2$ every one of the corresponding distances is **exactly one**. Indeed the two supports are disjoint there. At $x$ use the bound of half the squared distance by the individual information and Cauchy–Schwarz.

The first assertion follows by (4) at the square. For (6) fix $t\in(0,1)$ with $t\lambda\ln b>1$. Thin $V$ independently at rate $t$ of retention, obtaining $V'$. Conditional on its size, $V'$ is uniform. The [largest fiber bound (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) gives a simultaneous entropy lower bound $M-o(M)$ at $x$ on $V'$ in probability. Since the positive part of the worst shortfall is at most $M$, its conditional expectation given $V$ is $o(M)$ in probability by Markov's inequality. This applies even if the alphabets were chosen on $V$ before thinning. Deleting $r$ sites costs at most $r\ln b$ in entropy, by conditioning on their digits. Extend any choice on $A$ to $V$ and then thin, so the expected entropy on the thinned $A$ is still at least $M-o(M)$.

For fixed $A$ and alphabets, write $f(s)$ for the expected entropy on a density-$`s`$ thinning of $A$. It is concave and $f'(1)=\sum_i\mathsf I(U_i;Y)$ by the [single-site derivative](the-threshold-for-a-prescribed-central-bit-and-its-square.md#from-masked-entropy-to-a-derivative), which uses only independence of the digits. The embedding count gives $f(1)\le M+d\ln(5Cn)=M+o(M)$. Thus

~~~math
       0\le f'(1)\le\frac{f(1)-f(t)}{1-t}=o(M).
~~~

This proves (6). In particular the small information is established **on the same retained set** as exact separation at the square.

### A test by counting subsets on a sparse sample

For an explicit binary instance take $k=\lfloor qn\rfloor$ with $0<q<1/2$. At an $n$-bit prime and a multiplier $x$ of order greater than $p^{1/3}$, let $V$ be a uniform $k$-subset of $[0,n)$. For each nonempty $A\subseteq V$ and $i\in A$ put

~~~math
 \begin{aligned}
  N_i(z)&=\#\{U\subseteq A\setminus\{i\}:\ \textstyle\sum_{j\in U}x^j=z\bmod p\},
  \\ v_i(A)&=2^{-|A|}\sum_{z\bmod p}|N_i(z)-N_i(z-x^i)|.
 \end{aligned}
~~~

Let $P_n(q)$ be the maximum, over these primes and multipliers, of the probability that **there exists** an $A\subseteq V$ with

~~~math
       |A|\ge 0.99k,\qquad
       \#\left\{\sum_{i\in U} x^{2i}:U\subseteq A\right\}=2^{|A|},
       \qquad \sum_{i\in A}v_i(A)\le0.01 |A| .                       \tag{7}
~~~

Take an empty maximum to be zero. Then

~~~math
  \boxed{\displaystyle
     \lim_{q\downarrow0}\limsup_{n\to\infty}P_n(q)
      =\lim_{q\downarrow0}\liminf_{n\to\infty}P_n(q)
       =\begin{cases}
            0 &\text{under uniform exponential growth},
            \\ 1 &\text{if uniform exponential growth fails}.
         \end{cases}}                                                \tag{8}
~~~

Indeed under uniform growth $m_x(n)\gg n$ by the binary Sauer bound. Conditional on $i\in V$, the [permutation estimate for the expected overlap](when-one-power-becomes-hard-to-detect-in-random-order.md#any-nonzero-translation) gives $\mathbb E(1-v_i(V))\ll k/n$. Thus $\mathbb E\sum_{i\in V}(1-v_i(V))\ll k^2/n$. This sum can only decrease upon deleting sites by convolution. On (7) it is at least $(0.99)^2 k$, proving $P_n(q)\ll q$ at large $n$.

If growth fails, apply the [construction of prescribed measures](when-one-power-becomes-hard-to-detect-in-random-order.md#prescribing-the-scale-and-excluding-all-short-relations) with log measure chosen in $[0.58q,0.62q]$. The interval still contains $\gg_q 1/h$ candidate exponents at original log measure $h$, compared with $O_R(h^{-1/2})$ excluded exponents. Thus we may even require that no signed relation on at most $R(q)$ positions occurs at $x$ or $x^2$, for **any** prescribed finite $R(q)$. For each fixed sufficiently small $q$ the resulting unit has large-order reductions at every sufficiently large bit length, and $k/M$ stays strictly inside (5) for $B=1$. More precisely, if a lower limit stayed below one along $q_j\downarrow0$, take arbitrarily large violating lengths $n_j$ after choosing the units, so that $d_j\ln(6n_j)\le n_jH_j/j$. Pass to a subsequence with $k/M$ convergent. The two conclusions at (5) imply (7) with probability tending to one, a contradiction.

The remaining task in this formulation is to bound the probability in (7) away from one at arbitrarily small fixed densities and arbitrarily large lengths at each such density. The condition that the square reads **every** subset exactly is crucial to the restriction of the test.

## Keeping a prescribed central position

The retained set can be required to include a particular site $i$ a fixed positive fraction of the width from both ends, while nearly hiding its bit. More precisely take $B=1$ in (5). Include $i$ for certain and each other position independently at rate $q$ with $qn/M\to\lambda$. Call the result $V$. Then in probability one can select $A\subseteq V$ with

~~~math
 \boxed{\begin{aligned}
        &i\in A,\quad |V\setminus A|=o(|V|),\quad v_i(A)=o(1),
        \\ &\#\left\{\sum_{j\in U}x^{2j}:U\subseteq A\right\}
                                     =2^{|A|}.
 \end{aligned}}                                                       \tag{9}
~~~

In particular there is **no** representation of $x^{2i}$ as a signed sum of other retained squared powers. At $x$, injective matching of binary sums on $`A\setminus\{i\}`$ to sums translated by $x^i$ succeeds on a fraction tending to one.

To prove this, first take an interval of length $l=\lfloor(1-\delta)n\rfloor$, with any fixed sufficiently small $\delta>0$. On the interval on its own, retain every site independently with probability $q$. The conclusions of (5)–(6) apply by conditioning on size, since the size divided by $lH$ tends to $\lambda$ in probability. Choose a deletion set deterministically from this local sample to obtain distinct sums at the square, minimizing the number deleted and resolving ties by a fixed rule. For any $\epsilon>0$ mark as bad the deleted sites and the retained sites whose distance on the resulting set exceeds $\epsilon$. If the deleted fraction exceeds $\epsilon$, mark the whole sample as bad. The expected number of bad sites is $o(lq)$, by (6), Cauchy–Schwarz and uniform integrability of the sample size divided by $lq$.

Use the $n-l+1$ possible placements of this interval in the full list. They put the prescribed position $i$ at distinct local offsets, since $\delta$ is smaller than its fractional distance from both ends. Average the probability of a bad mark at these offsets conditional on inclusion there. The average is at most $o(lq)/(q(n-l+1))=o(1)$. Choose a placement attaining at most this average **before** drawing the forced sample. Translation of the interval just rescales both readings. Use the deletion rule on this placement and discard all positions outside. With high probability the fraction discarded outside is $\delta+o(1)$. The probability of a bad mark at $i$ tends to zero, giving the three required bounds up to $\epsilon+\delta+o(1)$. Since both constants may be arbitrarily small, this proves (9).

The same conclusion holds with exactly $k-1$ other sites sampled uniformly, $k/M\to\lambda$. One can choose independent retention at rate $q=(k-k^{2/3})/(n-1)$ and couple the other sites by a common permutation. With high probability the independent sample uses at most $k-1$ other positions and misses only $o(k)$ of the fixed-size sample. Discard the extra positions.

## The exact supremum of simultaneous stride ratios

For the ordinary binary dimension $m_x(n)$ there is always the elementary upper bound

~~~math
                     m_{x^j}(n)\le j\,m_x(n).                         \tag{10}
~~~

Multiply the chosen indices by $j$ and cut the resulting list at multiples of $n$. Each piece translates into a dissociated set at $x$.

Fix integers $J\ge2$ and $R\ge2$. Use the same orders and primes as in (7), optionally excluding all signed relations on at most $R$ positions at each $x^j$, $1\le j\le J$. Put

~~~math
         B_{J,R}(n)=\max_{p,x}\min_{1\le j\le J}
                             \frac{m_{x^j}(n)}{j\,m_x(n)}
~~~

with empty maximum zero. Then uniform exponential growth is equivalent to the existence of **one** fixed $J$ and $R$ such that

~~~math
                        \liminf_{n\to\infty} B_{J,R}(n)<1.            \tag{11}
~~~

In particular any strictly positive fractional saving on at least one member of a fixed finite list of strides suffices, even if the saving depends on the list. Under uniform growth take $m_x(n)\ge cn$ and $J>2/c$. The single term at $J$ gives the desired saving.

Conversely, under failure we prove that for **every** fixed $J,R$ and $\epsilon>0$ a positive proportion of primes at each sufficiently large bit length admit an input satisfying all the near equalities in (10) within a factor $1-\epsilon$. Let $`Q=\mathop{\mathrm{lcm}}(1,\ldots,J)`$. Choose an integer $t$ with

~~~math
                        (1-\epsilon)^t<\frac{\ln2}{\ln3}
~~~

for $0<\epsilon<1$. By the [prescribed-scale construction](when-one-power-becomes-hard-to-detect-in-random-order.md#prescribing-the-scale-and-excluding-all-short-relations) choose a unit $\theta$ of sufficiently small positive log measure $H$ retaining its degree under all powers, avoiding the short relations. For $a\le Q^t$ consider the dimension $m_{\theta^a}(n)$ in characteristic zero and set

~~~math
                   r(a)=\frac{m_{\theta^a}(n)\ln2}{naH}.
~~~

By (1) and the embedding count, for any $\delta>0$ one can take $H$ sufficiently small and then $n$ sufficiently large that simultaneously

~~~math
                  \frac{\ln2}{\ln3}-\delta\le r(a)\le 1+\delta .
~~~

For the lower bound this order of choices follows by contradiction from (1) along any sequence with $H\to0$ and $nH\to\infty$. Take $\delta$ small enough that $(1+\delta)(1-\epsilon)^t<(\ln2)/\ln3-\delta$. By (10), $r$ decreases weakly along divisibility. Moreover for fixed $a$ the numerator is subadditive in $n$, by cutting any dissociated set into two successive intervals and rescaling the second. Thus $r(a)$ has a limit as $n$ grows. Apply the comparison to the limits. By the strict slack one $a=Q^s$, $0\le s<t$, satisfies $r(aQ)>(1-\epsilon)r(a)$ for all sufficiently large $n$, and then $r(aj)>(1-\epsilon)r(a)$ for **all** $1\le j\le J$.

Reduce $\theta^a$ itself at a positive proportion of the primes using the [large-order estimate](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#reduction-preserving-the-entire-pair-sumset). The same algebraic unit works at every sufficiently large bit length. Taking $Q^t H<1/100$ ensures all required partitions transfer by the norm bound. This proves $\lim_n B_{J,R}(n)=1$ under failure. The minimum over the strides in (11) is important. They must all come close to equality at the **same** multiplier.

One can impose the same condition simultaneously on any fixed finite set of digit bounds $B$. In the argument replace $\ln2$ by $\ln(B+1)$ and $\ln3$ by $\ln(2B+1)$ for each dimension, and apply the telescoping argument to the product of their normalized ratios with $t$ chosen for the product of the lower bounds. Each factor decreases on divisibility, so a step retaining more than $1-\epsilon$ of the product retains that fraction of every factor. Reduction also preserves the bounded digit partitions. This extension still needs a strict fractional saving.
