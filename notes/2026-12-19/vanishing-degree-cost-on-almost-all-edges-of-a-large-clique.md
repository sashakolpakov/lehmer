# Vanishing degree cost on almost all edges of a large clique

The [common degree estimate](a-common-root-and-the-degree-cost-of-a-clique-missing-one-target.md#statements) controls a gcd. We strengthen it to the individual degrees and to the least common multiples on pairs. A key point is how few denominators we need to discard when turning the rational labels into integers. A qualitative concentration estimate on its own would lose the strict gain in the integer inequality.

## The result for binary sums

Use the hypotheses and nonexceptional indices of the [single missing residue graph](a-single-missing-binary-residue-and-the-number-of-colors.md#the-graph-and-a-sufficient-bound) under failure of uniform growth. In particular $n=2^j$ and $\kappa=n\ln(2)/S\to\infty$ where $S$ is the minimum log binary count at width $n$. Fix any sequence of cliques $\mathcal C$ of size $(1-o(1))\kappa$, each at one prime, such that every mixed array misses a residue even with digits $0,\ldots,Q$, for a common integer $Q\ge1$ which may vary with the clique. The original graph and the single target graph both allow $Q=1$.

Write $d_x$ for the degree of the axis lift at $x$, $D_{xy}=[d_x,d_y]$ for the least common multiple, and $b(x,y)$ for the least bound on the absolute values of signed integer coefficients representing $2^{-1}$ on the mixed array at $x,y$.

**Theorem.** There are subsets $\mathcal C'\subseteq\mathcal C$ of relative size tending to one on which

~~~math
            \max_{x\in\mathcal C'}\frac{\kappa d_x\ln(nQ)}{n}
              +\max_{x,y\in\mathcal C'}\frac{D_{xy}\ln(nQ)}{n}
                    \longrightarrow 0.                               \tag{1}
~~~

Moreover, for every fixed $A>0$, the proportion of distinct pairs in $\mathcal C$ satisfying

~~~math
                           b(x,y)\le(nQ)^A                             \tag{2}
~~~

tends to zero. Thus it would suffice, for instance, to obtain representations of this size on any fixed positive fraction of the pairs in every such near-maximal family. The proof does not give those representations.

## An integer bound for most rational labels

We give a quantitative truncation argument. Consider positive reduced fractions $a/b$ in a family of distinct labels, with pairwise bound

~~~math
             a b'+a'b\le K G,\qquad
           G=\gcd(a,a')\gcd(b,b'),\qquad K\to\infty.                  \tag{3}
~~~

Suppose for some fixed $b_0$ there are at least $\delta K$ labels with $b'=b_0$ and $\delta K\le a'\le H K$, with $\delta,H>0$ fixed. After passage to a subsequence, for every sufficiently large fixed integer $t$ and then all sufficiently large $K$, the number of exceptions to

~~~math
                          b\le t,\qquad a\le tK                         \tag{4}
~~~

is at most $K e^{-t^2}$. The threshold for $K$ may depend on $t$.

### Numerators with a small contribution from the first primes

Put $Z=t^6$. For every sufficiently large fixed $t$, at least $\delta_1 K$ of the indicated numerators $a'$ satisfy

~~~math
                    \prod_{\ell\le Z}\ell^{v_\ell(a')}\le \sqrt t       \tag{5}
~~~

with $\delta_1>0$ independent of $t$. Here and below $\ell$ ranges over primes. We justify this assertion including the subsequence.

Pass to a subsequence along which the measures putting mass $1/K$ at each indicated numerator in the profinite integers converge weakly. This amounts to taking limits for the counts in every fixed residue class. The limit has mass at least $\delta$ and is dominated by $H$ times Haar probability by counting integers through $HK$. Write its density as $f$.

Under Haar probability the valuations are independent with $\Pr(v_\ell\ge k)=\ell^{-k}$. The event (5) has probability bounded below by an absolute constant even conditionally on any fixed residue class, for all sufficiently large $t$ depending on the class. Indeed for $Y=t^{1/32}$ the mean log contribution through $Y$ is

~~~math
        \sum_{\ell\le Y}\frac{\ln\ell}{\ell-1}+O_{\rm class}(1)
                       \le 2\ln Y+O_{\rm class}(1).
~~~

The finite set of primes in the modulus accounts for the conditional error. The elementary bound $\sum_{\ell\le Y}(\ln\ell)/\ell\le 2\ln Y$ follows by using $\lfloor Y/\ell\rfloor\ge Y/(2\ell)$ in the factorization of $\lfloor Y\rfloor!$. Replacing $\ell$ by $\ell-1$ in the denominator adds a bounded amount. By Markov's inequality at least half the conditional mass eventually has contribution at most $(\ln t)/2$. Independently the probability of avoiding all primes in $(Y,Z]$ is bounded below by a positive constant, since

~~~math
              \sum_{Y<\ell\le Z}1/\ell\le 2\ln Z/\ln Y .
~~~

This gives an absolute lower bound $c_0>0$ for the conditional probability. Approximate $f$ in $L^1$ by its nonnegative averages on classes of one fixed modulus to within $c_0\delta/4$. Integrating first against this approximation gives a lower bound $c_0\delta$ for (5) for large $t$. For each fixed $t$ the event is a union of residue classes of a finite modulus, since the allowed valuations are bounded. Passing back to the finite families proves the claim with $\delta_1=c_0\delta/2$.

### Counting the exceptions

For an exceptional $a/b$ write $W=\max(b,a/K)>t$. By (3), for every one of the $\delta_1 K$ test numerators,

~~~math
                \gcd(a,a')\ge c_1 W,\qquad c_1=\min(1,\delta/b_0).
~~~

The small primes contribute at most $\sqrt t$ by (5). Hence for sufficiently large $t$ the log contribution to this gcd above $Z$ is at least $(\ln W)/3$. Summing over the test numerators and counting all multiples of prime powers up through $HK$ gives

~~~math
    U_Z(a):=\sum_{\substack{\ell\mid a\\\ell>Z}}\frac{\ln\ell}{\ell-1}
                  \ge c_2\ln W,\qquad c_2=\delta_1/(3H).              \tag{6}
~~~

For any real $X\ge1$ and $s=t^3$ we have

~~~math
    \frac1X\sum_{a\le X} e^{sU_Z(a)}
        \le \prod_{\ell>Z}\left(1+
               \frac{\exp(s\ln\ell/(\ell-1))-1}{\ell}\right)
        \le 2
~~~

for large $t$. The first inequality follows by expanding in squarefree divisors and counting multiples. The log of the product is $O(s\ln Z/Z)=o(1)$, by summing over all integers above $Z$.

In a block $R<W\le 2R$, $R=2^i t$ for $i\ge0$, we have $b\le2R$ and $a\le 2RK$. By (6) and this exponential moment there are at most $8K R^{2-c_2t^3}$ such pairs. Summing gives the claimed $Ke^{-t^2}$ bound for all sufficiently large $t$. This proves (4) with the stated exception count.

## Applying the strict integer inequality

By the [edge cost (2)](a-common-root-and-the-degree-cost-of-a-clique-missing-one-target.md#statements) we can take a common $K=(1+o(1))\kappa$ such that for distinct vertices

~~~math
            L(d_x,d_y)+\lambda D_{xy}\le K,\qquad
          \lambda=\frac{\ln(nQ)}{n H_0}\sim
                         \frac{\kappa\ln(nQ)}{n\ln 2},                \tag{7}
~~~

where $H_0$ is the common log measure and $L$ is the numerator plus denominator of the reduced ratio. The distinct degrees number $(1/2+o(1))K$ since each occurs at most twice and reduction up to sign modulo a prime just above $K$ gives the matching upper bound.

Start with any subsequence. Apply the [volume bound and median concentration](a-sharp-volume-bound-for-cliques-of-rational-labels.md#an-arithmetic-theorem) to these degrees. Since $3/(2\pi)<1/2$, one of the two median scales is bounded. After passage to a further subsequence, for one common positive rational $q$ at each width we have one of the following forms throughout the set, using reduced positive fractions.

~~~math
          \text{I.}\quad d_x=q\,a/b,\qquad
          \text{II.}\quad d_x=q\,b/a.                                \tag{8}
~~~

Here $b$ is the coordinate with bounded scale. Its scale is bounded below by a positive constant since $b\ge1$ and the scaled coordinates are tight. The other scale is comparable to $K$. Thus (3) holds and some fixed $b_0$ occurs with $\gg K$ distinct $a$ in a fixed interval $[\delta K,HK]$, after another subsequence if needed. Apply (4) to this family.

We claim

~~~math
               \lambda q K=o(1)\quad\text{in I},\qquad
               \lambda q/K=o(1)\quad\text{in II}.                    \tag{9}
~~~

Suppose the corresponding quantity is at least $\xi>0$ along a subsequence. Fix $t$ sufficiently large and retain the fractions in (4). With $M=t!$ the labels $i=M a/b$ are distinct positive integers. Write $m$ for their number, so

~~~math
          (1/2-e^{-t^2}-o(1))K\le m\le(1/2+o(1))K.
~~~

For two such labels $i,i'$ one has

~~~math
       [i,i']=M aa'/G,\qquad
       D_{xy}=
        \begin{cases}
             q aa'/G &\text{in I},
             \\ q bb'/G &\text{in II}.
        \end{cases}
~~~

These follow by taking maximum valuations separately at each prime. Since $a,a'\le tK$ and $b,b'\ge1$, both cases give $\lambda D_{xy}\ge \xi [i,i']/(M t^2 K)$. Also $L(d_x,d_y)=L(i,i')$. For $c=\xi/(3Mt^2)$, (7) now gives

~~~math
                  L(i,i')+(c/m)[i,i']\le K .
~~~

The [strict integer inequality (6)](a-common-root-and-the-degree-cost-of-a-clique-missing-one-target.md#an-integer-inequality-with-a-least-common-multiple-penalty) gives a distinct pair with left side greater than $(2+10^{-7}\min(c,1)^4)m$ for sufficiently large $K$ at this fixed $t$. This is impossible since

~~~math
                  e^{-t^2}=o\big((t!\,t^2)^{-4}\big)
                     \qquad(t\to\infty).
~~~

This proves (9).

For each fixed large $t$, discard also labels with $a<K/t^2$, at most $K/t$ more by $b\le t$. In I the remaining $\lambda d_x$ and $\lambda D_{xy}/K$ are bounded by $t\lambda q K$ and $t^2\lambda q K$ respectively. In II the bounds are $t^3\lambda q/K$ and $t^2\lambda q/K$. They tend to zero by (9). Each discarded label costs at most two vertices. Letting $t$ increase slowly gives (1) on the extracted subsequence. This proves (1) on the full sequence, since otherwise the minimum over nonempty subsets of the discarded fraction plus the left side of (1) stays bounded away from zero on some subsequence.

## The size of the coefficients

We verify that for all but a vanishing fraction of pairs the first term of (7) stays sufficiently far from the upper endpoint. More precisely,

~~~math
       \lim_{u\downarrow0}\limsup_{j\to\infty}
           \Pr_{x\ne y}\big(L(d_x,d_y)\ge (1-u)K\big)=0               \tag{10}
~~~

for uniform ordered distinct vertices. Work on the same extracted subsequences as before. Fix $t$ and restrict to (4). For $0<u<1/2$ a pair counted here has $G\le4t^2$ by (3) and

~~~math
                   (1-u)KG\le ab'+a'b\le KG.
~~~

For fixed $a,b,b',G$ this leaves $O_t(uK+1)$ possibilities for $a'$. There are only $O_t(1)$ choices of $b',G$ for each first label. Thus the proportion is at most $O(e^{-t^2})+O_t(u+1/K)$ for large $K$. Let $u$ decrease to zero and then $t$ grow. A subsequence violating (10) would have the same contradiction, using monotonicity in $u$.

Now fix $u>0$. For $L(d_x,d_y)<(1-u)K$ we have $\ln p-nH_0 L(d_x,d_y)\ge (u/2)\ln p$ eventually. The [signed representation estimate (3)](a-common-root-and-the-degree-cost-of-a-clique-missing-one-target.md#statements) gives

~~~math
         \ln b(x,y)\ge \frac{u\ln p}{2D_{xy}}-O(\ln n).
~~~

By (1) the right side divided by $\ln(nQ)$ tends uniformly to infinity on the retained pairs. The discarded vertices cost a vanishing fraction, and (10) takes care of the remaining upper endpoint as $u$ decreases. This proves the assertion about (2).
