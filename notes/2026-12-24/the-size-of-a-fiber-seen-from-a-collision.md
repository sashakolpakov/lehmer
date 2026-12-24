# The size of a fiber seen from a collision

## The two laws on subsets

Take a nontorsion algebraic unit $\beta$ with $H=\ln M(\beta)$ tending to zero. Put $L=\ln(1/H)$. Choose an $r$-subset $A$ of $[0,n)$ uniformly. Let $B(A)$ count the $r$-subsets with the same sum of powers of $\beta$, including $A$ itself. If instead we choose an ordered pair of subsets of equal sum uniformly, the first subset has its original probability multiplied by $B(A)/\mathbb E B(A)$. The two laws can give very different answers.

All results below apply verbatim to the ordinary sums modulo a prime on [arbitrarily long reductions](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list) of these units. Indeed a nonzero difference of subset sums has absolute norm at most $n^D e^{nH}$ for degree $D$, which is less than the prime there. The ordinary binary log count per position on those reductions is asymptotic to $H$. We use natural logarithms throughout.

Write $g$ for the largest $`\ln|z|`$ among the conjugates of modulus above one. We will distinguish two hypotheses.

* The weaker one is $\ln(1/g)\sim L$. It allows every expanding root to account for a vanishing fraction of the log measure.
* The stronger one is tightness of the log masses. For each $\epsilon>0$ a bounded number of expanding conjugates must carry at least $(1-\epsilon)H$, uniformly eventually. This implies $g\gg H$.

**Theorem 1.** Suppose $r\sim K n H^2$, $K>0$ fixed, with $D\ln(20n)=o(nH^2)$. Under tightness, for every fixed real $\theta$,

~~~math
       \boxed{\displaystyle
       \lim\frac1r\ln\mathbb E B(A)^{1+\theta/L}
                          =\Psi(4K e^\theta),\qquad
       \Psi(x)=\begin{cases}
                        0&x\le1,
                        \\ \ln x-1+1/x&x>1 .
                       \end{cases}}                                    \tag{1}
~~~

Thus the transition is at $\theta=-\ln(4K)$. In particular under the uniform **pair** law, writing $A'$ for the second subset,

~~~math
      \boxed{\displaystyle
       \frac{\ln B(A)}{rL},\quad
       \frac{|A\setminus A'|}{r}
                 \ \longrightarrow\ \left(1-\frac1{4K}\right)_+
                           \quad\text{in probability}.}               \tag{2}
~~~

For any fixed positive tolerance the exceptional probabilities decrease exponentially in $r$. At $K=1$, a typical collision samples a fiber with $\exp((3/4+o(1))rL)$ members. Under the original uniform subset law, the chance to see such a fiber is exponentially small on the larger scale $rL$.

**Theorem 2.** Take fixed $p>1$ and $`1<\xi\le2`$, with $r\asymp n H^\xi$ and $D\ln(20n)=o(r)$. For $`1<p<2`$ assume only $\ln(1/g)\sim L$. For $p\ge2$ there is no condition on the conjugates beyond the unit hypotheses. Then

~~~math
        \boxed{\displaystyle
          \frac{\ln\mathbb E B(A)^{p-1}}{rL}\longrightarrow (p-\xi)_+ .} \tag{3}
~~~

For fixed $`p<\xi`$ the upper bound improves to $O(r H^\delta)$ on the **unnormalized** logarithm for some $\delta>0$ depending on $p,\xi$. At $p=\xi$ the logarithm is $O(r)$ if $g\gg H$. For comparison, [fractional moments without a restriction on the roots](recovering-a-subset-under-fractional-powers-of-its-fiber-size.md) give recovery on a smaller range of $p,\xi$.

These limits describe possible obstructions to uniform growth. They do not establish the existence of a sequence with $H\to0$.

## A lower bound from two intervals

Write $N=\binom nr$ and $q=p-1>0$. Fix $`0<\alpha\le1`$, put $j=\lfloor\alpha r\rfloor$, $w=\lfloor2j/H\rfloor$ and restrict $A$ to have exactly $j$ positions in $[0,w)$. Here $w/n\to0$ and $j/w\to0$. Hold the remainder of $A$ fixed. Its initial $j$ positions have at most $\exp(2j+o(r))$ sums by [boxing the conjugates](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list). The mean of the $q$-th power of the size of a fiber under uniform initial choices is at least the $q$-th power of the number of choices divided by that bound raised to $q$. This follows by convexity of $x^{1+q}$ applied to all the fiber sizes. Hence

~~~math
        \mathbb E B(A)^q\ge
        \frac{\binom{n-w}{r-j}\binom wj}{N}
            \left(\binom wj e^{-2j-o(r)}\right)^q .                    \tag{4}
~~~

For bounded $q$, the log of this bound divided by $r$ is

~~~math
 \alpha\left[(1+q)\ln(2/H)-\ln(n/r)-q\right]
                   -(1-\alpha)\ln(1-\alpha)+o(1).
~~~

Indeed $\ln\binom wj=j(1+\ln(2/H))+o(r)$ and removing $w$ positions from the second interval costs $o(r)$ on the log scale. At $q=1+\theta/L$ and $r\sim K n H^2$, maximize the expression over $\alpha$, including $\alpha=0$ by $B\ge1$. This gives the lower bound in (1). At fixed $q=p-1$ it gives (3) from below by taking just the two endpoints.

## Separating the number of changed sites

Let $`B_j(A)`$ count the alternatives $A'$ with $`|A\setminus A'|=j`$. We need two estimates, one on the average number of alternatives and one on the largest number at a specified sum. Write $`R_{2j}`$ for the number of signed returns on $2j$ distinct sites, with $j$ signs of each kind. Then

~~~math
   \mathbb E B_j(A)=R_{2j}\binom{n-2j}{r-j}/N,\qquad
   \frac{\binom{n-2j}{r-j}}N\le\frac{(r)_j}{(n-r)^j}.                  \tag{5}
~~~

The common sites are chosen off the return. Moreover $`\mathbb E B_0(A)=1`$. There is an absolute constant $`c_0>0`$ such that for $`u=c_0H`$,

~~~math
        R_{2j}\le u^{-2j}\exp(O(nH^3)),\qquad
        \max_A B_j(A)\le \binom rj u^{-j}\exp(O(nH^2)).               \tag{6}
~~~

For the first use the signed return bound from the [quadratic exponential moment estimate](quadratic-exponential-moments-by-reinserting-pairs.md#the-leading-coefficient-on-a-fixed-fraction-of-the-interval). Indeed each Fourier coefficient of $1+2u\cos y$ is dominated by the corresponding one of $`e^{4u\cos y}/I_0(4u)`$ for small $u$, where $`I_0`$ is the constant Fourier coefficient. Thus the signed series has log at most $O(nu^3)$. Under tightness the first bound holds with $\exp(o(r))$ and **any** $u=\lambda H/2$, $`0<\lambda<1`$ fixed, by the [simultaneous primitive count (11)](primitive-returns-at-several-expanding-conjugates.md#the-first-correction-to-the-gaussian-moments) and decomposition into primitive returns.

For the second estimate choose which $j$ sites to remove. For any prescribed target, the number of $j$-subsets with that sum times $u^j$ is at most

~~~math
   \mathbb E_\chi\prod_{i\lt n}|1+u\chi(\beta^i)|
               \le e^{nu^2/2}\mathbb E_\chi
                        e^{u\Re\sum_{i\lt n}\chi(\beta^i)}
               \le \exp(O(nH^2))
~~~

by Fourier inversion at a Haar character and the same quadratic estimate. This works even when some sites must be avoided.

When $q\ge1$ use $`\mathbb E B_j^q\le\mathbb E B_j(\max B_j)^{q-1}`$. At fixed $q$ this gives an upper bound $(p-\xi)jL+O(r)$ on the log by (5) and (6), sufficient for (3) in this range. The power of the sum over $j$ costs at most another factor $(r+1)^{q-1}$ by convexity. At $q=1+\theta/L$ with $\theta\ge0$, the maximum contributes at most $\theta j+o(r)$ to the logarithm. We next derive the corresponding saving for negative $\theta$.

## Describing one side of a signed return

We now assume $\ln(1/g)\sim L$. Fix $`0<\kappa<1`$ and a sufficiently small absolute $a>0$, say $a=1/16$. We construct a nonnegative function $`D_b(U)`$ of a subset $U$ of sites, for any real $b>0$. The symbol $`D_b`$ denotes a cost, independent of the degree $D$. Two inequalities will be used, for $0\le j\le r$,

~~~math
 \boxed{\begin{aligned}
       \sum_{|U|=j} e^{-D_b(U)}
                       &\le (C/g)^j \exp(C n g e^{-b}),
       \\ \sum_{U,V}e^{\lambda D_b(U)}
                       &\le (C/g)^{2j}\exp(C n g^{2+\nu}),
                 \qquad \lambda b\le\kappa\ln(1/g),
                        \ 0\le\lambda\le\Lambda .
 \end{aligned}}                                                       \tag{7}
~~~

Here the second sum is over disjoint $j$-sets with equal sums. The exponent $\nu>0$ and constants can depend on $\kappa$ and the fixed finite bound $\Lambda$. In the construction replace $a$ by $a/\max(1,\Lambda)$ and denote the resulting number by $`a_0`$.

A nonempty chain consists of increasing sites. We charge $b$ for starting it and $`a_0 g`$ per unit of span, giving total cost

~~~math
                    b+a_0 g(\max U-\min U).
~~~

We also allow certain exceptional patterns of bounded size at cost $b$ per translated pattern. For a sufficiently large fixed integer $`k_0`$ use the nonempty positive parts of every primitive signed return of length at most $`k_0`$, including both orientations. A primitive return has no nonempty proper zero subsum. There are boundedly many such patterns up to translation by the [rank-one estimate (3)](balanced-assignments-for-short-equations-and-half-matchings.md#counting-with-arbitrary-coefficients-and-varying-equations). Take $`D_b(U)`$ to be the minimum total cost of partitioning $U$ into chains and allowed patterns. The empty set costs zero.

For the first bound use a variable $v=cg$ per site. Chains with a fixed first site have total weight at most

~~~math
            e^{-b}v\sum_{l\ge0}
                  \left(v\sum_{d\ge1}e^{-a_0gd}\right)^l
                         \le C g e^{-b}
~~~

if $c$ is small enough. The additional patterns have the same bound. Sum over first sites and allow all subsets of the resulting objects, dropping the disjointness requirement for an upper bound. The resulting product is bounded by $\exp(C n g e^{-b})$. Extract the estimate at size $j$ by division by $v^j$.

### A tree using one conjugate

We prove the second bound by counting primitive returns with an extra weight for their positive side. Evaluate at one conjugate $z$ with $`\ln|z|=g`$. Choose the integer cutoffs uniformly for small $g$ throughout. A nonzero block sum $X$ has height $`\ln|X|`$ and direction $`X/|X|`$. Translating the block multiplies its value by a power of $z$.

We use the [decreasing height construction](primitive-returns-at-a-nonreal-expanding-conjugate.md#primitive-sums-of-unrestricted-span) with threshold $g$. Start with the singleton terms, sort the current blocks by decreasing height, and replace the shortest prefix whose sum divided by the modulus of its last block has modulus at most $g$. Such a prefix exists by the zero total, and has at least two children. Only the final replacement can give zero. A zero at this conjugate gives a zero at the original unit since the coefficients are integers. This gives a plane tree with $k$ leaves and $d$ internal vertices, each having at least two children.

At each vertex put all its immediate positive leaf children into **one** chain, if there are any. They may be separated in the ordering by internal children or negative leaves. A leaf at position $i$ has height $gi$. Hence the cost of the positive side is bounded by

~~~math
                    b d+a_0\sum s,                                   \tag{8}
~~~

where the sum uses every gap $s\ge0$ between consecutive child heights at every vertex. Indeed the gaps at one vertex telescope across any two of its leaf children. This is why each vertex pays at most one start cost.

To count the possibilities, fix the children up to separate translations. For a running prefix value, divide by the power of $z$ corresponding to the chosen translation of the most recent child and by the modulus of its untranslated value. Call the result $x$. Its modulus is the actual prefix modulus divided by the latest child modulus. The next child updates this to

~~~math
                 y=e^{s+\mathrm i\phi(s)}x+w,\qquad |w|=1,
~~~

where $w$ is fixed by its representative and $s$ runs over a translate of $g\mathbb Z$ in the nonnegative half-line. The phase is determined by the relative integer translation, which is determined uniquely by $s$. There are no additional continuous choices. Initially $`|x|=1`$, and before each further step $`|x|>g`$.

Define $`f(x)=|x|^{-1/2}`$ for $`0<|x|\le1`$ and $`f(x)=|x|^{-2}`$ otherwise. Uniformly for $0\le a'\le1/8$ and all the above data,

~~~math
        \sum_{s:\,|y|>g} e^{a's} f(y)\le(C/g)f(x),
        \qquad
        \sum_{s:\,|y|\le g} e^{a's}\le C f(x).                        \tag{9}
~~~

To verify this put $`h=|x|`$. If $e^sh\le1/2$, the first sum in this range is $O(g^{-1}h^{-1/2})$ by summing the geometric progression with exponent $1/8$. If $e^sh\ge2$, use $`|y|\ge e^sh/2`$ and sum the decreasing geometric series from the first such point, giving $O(g^{-1} h^{-1/8})$ for $h\le1$ and $O(g^{-1} h^{-2})$ otherwise. On $`1/2<e^sh<2`$, the factor $e^{a's}$ is at most $C h^{-1/8}$ for $h\le2$. The bound $`|y|\ge|e^s h-1|`$ gives $O(1)$ choices when $`|y|\le g`$. For the other choices group the values of $`|e^sh-1|`$ in intervals of length $g$. Each has $O(1)$ points and the sum of $f(y)$ is bounded by $`C g^{-1/2}\sum_{l\le 2/g}(1+l)^{-1/2}\ll g^{-1}`$. This proves (9).

There are $k-1$ gaps. Exactly $d$ are finishing gaps at vertices. The second estimate of (9) pays for each finishing gap and the first estimate pays for each other gap. This includes the root by allowing the larger event $`|y|\le g`$. Iteration starts from unit modulus at every vertex. The bound is uniform in the child representatives, so it can be applied at the parent after counting the subtrees. Shapes, signs and tree choices cost at most $C^k$, since plane trees on at most $2k-1$ vertices admit depth-first encodings of length at most $4k$. Thus the sum of $\exp(a'\sum s)$ over the primitive returns of length $k$ with $d$ internal vertices up to translation is at most

~~~math
                        C^k g^{-(k-1-d)} .                           \tag{10}
~~~

One may fix a representative and resolve ties once for each translation class.

### Paying for the starts of chains

Multiply by $u^k$ with $u=cg$, where $c>0$ is sufficiently small. For each primitive class use (8) and (10) at $`a'=\lambda a_0`$. At given $k,d$ the resulting sum with weight $`e^{\lambda D_b}`$ is at most

~~~math
                       (Cc)^k g^{1+(1-\kappa)d}.                    \tag{11}
~~~

It suffices to make the sum over $k,d$ of order $g^{2+\nu}$ per possible translate. For $`d\ge d_0`$ this follows directly by taking $`d_0`$ so that $`(1-\kappa)d_0>2`$. For $`k>C_1\ln(1/g)`$ the geometric tail alone suffices with $`C_1`$ large enough.

In the remaining range with $`d<d_0`$ use Cauchy–Schwarz between the count $`(2k)^{C_2 k}`$ from the rank-one estimate and (10) at $`a'=2\lambda a_0`$. The result, including the site and start weights, is at most

~~~math
        (Cc)^k (2k)^{C_2 k/2}
                      g^{(k+1+d)/2-\kappa d}.
~~~

Since $`k\le C_1\ln(1/g)`$ the power of $2k$ costs at most $g^{-k/8}$ for small $g$. The bound sums to $O(g^3)$ for $`k>k_0`$ with $`k_0`$ sufficiently large depending on $`d_0`$. For $`k\le k_0`$ use the allowed patterns instead. There is no nonempty return on one or two distinct sites, so this part costs at most $C g^{3-\kappa}$. This proves the claim with some $\nu>0$.

Each class has at most $n$ translates. Partition an arbitrary return into primitive pieces. Their positive parts are disjoint, so the sum of their costs bounds the cost of the whole positive side. Sum over all sets of translated primitive pieces and use the product bound as before. Division by $u^{2j}$ proves (7).

## Interpolating the two counts

For each $A$ let $`D_j(A)`$ be the minimum of $`D_b(U)`$ over its $j$-subsets. Every alternative at distance $j$ gives one such subset. By (5) and (7), writing $\ell=\ln(1/g)$,

~~~math
 \begin{aligned}
  \ln\mathbb E e^{-D_j(A)}
           &\le j\big(\ell-\ln(n/r)+O(1)\big)+C n g e^{-b},
  \\ \ln\mathbb E B_j(A)e^{\lambda D_j(A)}
           &\le j\big(2\ell-\ln(n/r)+O(1)\big)+C n g^{2+\nu}.
 \end{aligned} \tag{12}
~~~

Indeed sum the first bound over all $j$-sets with their probability $`(r)_j/(n)_j`$ of inclusion. For the second, use the positive side of the return as the candidate in the minimum and then choose the common positions. A zero expectation is interpreted as having log $-\infty$.

For $`0<q<1`$ and $\lambda\ge(1-q)/q$ put $v=(1-q)/\lambda$. By Hölder,

~~~math
   \mathbb E B_j^q
     \le (\mathbb E B_j)^{q-v}
        \left(\mathbb E B_j e^{\lambda D_j}\right)^v
        \left(\mathbb E e^{-D_j}\right)^{1-q}.                       \tag{13}
~~~

The exponent of the cost cancels pointwise. Omit factors of exponent zero.

First suppose $`p<2`$ is fixed and $q=p-1$. Take $\lambda=(1-q)/q$, $b=(\xi-1+\epsilon)L$. We need $`\lambda(\xi-1+\epsilon)<1`$ for some $\epsilon>0$ to take $`\kappa<1`$ in (7). This holds for all $p\ge\xi$ under consideration, since at $p=\xi$ the product before increasing the start cost is $2-\xi$. It also holds for $p$ just below $\xi$. Choose $\Lambda$ large enough and use $\ell\sim L$. For some $`\delta_1>0`$ we have $`ng e^{-b}+ng^{2+\nu}=O(rH^{\delta_1})`$. Thus (12) and (13) give

~~~math
      \ln\mathbb E B_j^q
               \le j\big(p\ell-\xi L+O(1)\big)+O(rH^{\delta_1}).       \tag{14}
~~~

Use $`(\sum_j B_j)^q\le\sum_j B_j^q`$. When $`p<\xi`$ the sum of the geometric bounds has log $O(rH^\delta)$ for sufficiently small $\delta>0$, since its ratio is at most $H^{(\xi-p)/2}$ and $r\ge1$. This extends to every smaller $p>1$ by monotonicity since $B\ge1$. For $p\ge\xi$ take the largest term with an extra factor $r+1$. This proves (3) and the asserted error bounds.

For (1) take $`\theta<0`$ and $q=1+\theta/L$. Choose $\lambda=1/4$, $b=2L$, $\kappa=3/4$ and $\Lambda=1$, so $v=O(1/L)$ and $\ell=L+O(1)$ under tightness. The second line in (12) is $O(r)$ from above and the first line is at most $-jL+O(r)$. Thus the last two factors of (13) contribute at most $\theta j+o(r)$ in the logarithm. For the first factor use (5) and the sharper version of (6) under tightness. The resulting upper bound for $`\ln\mathbb E B_j`$ is finite and $O(r)$ in magnitude, so multiplying that bound by $q-v=1+O(1/L)$ changes it by $o(r)$.

Combining with the case $\theta\ge0$ already handled, at every fixed $`0<\lambda_0<1`$ use $`u=\lambda_0 H/2`$ in the sharper bound on $`R_{2j}`$. For $\alpha=j/r$ we get uniformly

~~~math
 \frac1r\ln\mathbb E B_j^{1+\theta/L}
   \le\alpha\ln(4K e^\theta/\lambda_0^2)
       -\alpha-(1-\alpha)\ln(1-\alpha)+o(1).                         \tag{15}
~~~

Here $`\ln((r)_j/r^j)=-r[\alpha+(1-\alpha)\ln(1-\alpha)]+O(\ln(2r))`$ including $j=r$. Take the maximum, sum as before and let $`\lambda_0`$ increase to one. This completes (1).

## What the two ways of sampling see

At $\theta=0$ the limiting upper function in (15) at $`\lambda_0=1`$ has a unique maximum at $`\alpha_*=(1-1/(4K))_+`$. By (1) the total expected count attains that exponent. Since under the pair law the probability of $j$ changes is $`\mathbb E B_j/\mathbb E B`$, any closed set of proportions missing the maximum has exponentially small probability.

For the fiber size, the normalized log moment generating function at speed $r$ under the pair law is

~~~math
       \frac1r\ln\mathbb E_{\rm pair}
                    \exp\left(\theta\frac{\ln B}{L}\right)
          \longrightarrow \Psi(4K e^\theta)-\Psi(4K).
~~~

The derivative at zero exists and equals $`\alpha_*`$ even when $4K=1$. Apply the exponential Markov inequality at small parameters of both signs to obtain (2).

For $`\alpha_*>0`$ and $`0<\epsilon<\alpha_*`$ let $`E_\epsilon`$ denote the event that $\ln B/(rL)$ is within $\epsilon$ of $`\alpha_*`$. Under the ordinary uniform subset law we have

~~~math
   -\alpha_*-\epsilon\ \le
       \ \liminf\frac{\ln\Pr(E_\epsilon)}{rL}
     \ \le\ \limsup\frac{\ln\Pr(E_\epsilon)}{rL}
          \ \le\ -\alpha_*+\epsilon .                              \tag{16}
~~~

Indeed multiply the pair probabilities by $\mathbb E B/B$, using $\ln\mathbb E B=O(r)$. In particular the two limits agree after sending $\epsilon$ to zero.

Even without tightness there is a bound at the matching size for every unit. By (5) and (6), $`\ln\mathbb E B=O_K(r)`$ there. Consequently under the uniform subset law $`\Pr(\ln B\ge b r L)\le\exp(-b rL+O_K(r))`$ for every $b>0$. Controlling the contribution of these rare subsets to the full collision count is essential. A bound only on the typical fiber under uniform sampling does not give the [required moment inequality](where-the-gaussian-moments-must-break-down.md#an-order-specified-by-the-ordinary-subset-count).
