# Matching at every nonzero translation of the ordinary walk

Draw $m$ independent uniform indices from the integers in $[0,n)$ and sum the corresponding powers of $x$. Let $`\mu_m`$ be the law of the sum, $`V_m`$ its entropy in nats and

~~~math
     B_m(y)=\sum_z\min(\mu_m(z),\mu_m(z-y)),\qquad
     b_m=\sup_{y\ne0} B_m(y).
~~~

Thus $`B_m(y)`$ is the fraction of words that can be matched across a change of sum by $y$. Each word can be used once on each side. The [matching of two lists](matching-two-lists-of-ordinary-walks-after-changing-one-power.md#a-finite-counting-question) corresponds to $y=x^i-x^j$. Here we allow **any** nonzero target, even the one maximizing overlap for the given walk.

## The uniform bound

Let $r$ be the largest number of powers in the list having all binary sums distinct. For powers of any nonzero field element and every $m\ge1$,

~~~math
          \boxed{\displaystyle
                b_m\le\frac{4(V_m+1+\ln(m+1))}{r\ln2}.}               \tag{1}
~~~

Write $`S=\log_2|\Sigma|`$ for the log number of distinct binary sums on all $n$ sites. Let $\delta=S/n$, $L=\ln(e/\delta)$ and $m=\lceil S^2/n\rceil$. Then for $n$ distinct powers, with an absolute implied constant,

~~~math
                  b_m\ll \delta L^2+\frac{L\ln(en)}{S}.              \tag{2}
~~~

Indeed the [binary shattering bound](a-common-set-of-positions-for-matching-every-power.md#the-two-entropy-estimates) gives $S\ln2\le r\ln(en/r)$, hence $r\gg S/L$ by monotonicity and testing $r=cS/L$ for small fixed $c$. Count multisets to get $`V_m\le m\ln(e(n+m)/m)`$. The second term in (2) accounts for rounding. For a multiplier of order at least $n$ at an $n$-bit prime, the [all-prime lower bound (2)](../2026-12-21/distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime) gives $S\ge r\gg n/\ln^3 n$ for large $n$. Thus $`b_m\ll\delta L^2`$ there. In particular **at every sequence of these prime inputs with $\delta\to0$ every nonzero matching fraction tends to zero**. Conversely a positive lower bound for $\delta$ gives a positive matching fraction already for $y=x-1$, by the [first occurrence swap](matching-two-lists-of-ordinary-walks-after-changing-one-power.md#a-finite-counting-question).

There is a bound with leading constant one. Use either an $n$-bit prime with the order condition and local cutoff $\gamma$ of the [sampling theorem](entropy-from-any-fixed-number-of-choices-at-a-random-power.md#the-sampling-theorem), or a nontorsion algebraic unit with $\gamma=\ln M(x)$ its log Mahler measure. For $`0<\sigma\le\gamma`$, $\sigma\to0$, $n\sigma\to\infty$, uniformly for $1\le m=O(n\sigma)$,

~~~math
                        \boxed{\displaystyle
                  b_m\le\frac{V_m}{n\sigma}+o(1).}                  \tag{3}
~~~

For example $m\sim\lambda n\sigma/\ln(1/\sigma)$ gives $`b_m\le\lambda+o(1)`$ by multiset counting. We do not require that $x$ at a prime come from a particular sequence of reductions or that the degree of a unit be small relative to $n$.

## Placing many translated windows in a single sum

For an integer $q\ge2$ take independent Poisson digits of mean $t/n$ on $[0,qn)$, and let $Z$ be their sum with weights $x^i$. With $T$ Poisson of mean $t$,

~~~math
                  \mathsf H(Z)\le q(\mathbb E V_T+1+\ln(t+1))
                               \le q(V(t)+1+\ln(t+1)),              \tag{4}
~~~

where $V$ linearly interpolates the $`V_m`$. Indeed each block of length $n$ has a Poisson total, of entropy at most $1+\ln(t+1)$ by comparison to a geometric law. Given that total its sum is a rescaled ordinary walk. The successive increments of $V$ decrease by data processing, since they are the information on the first index given successively noisier sums. This gives the last inequality.

Fix $y\ne0$. For each $0\le i\le(q-1)n$ the window $[i,i+n)$ occurs in the Poisson sum. Therefore

~~~math
          \sum_z\min(\Pr(Z=z),\Pr(Z=z-x^iy))
                            \ge\Pr(T\ge m)B_m(y).                    \tag{5}
~~~

For the window alone, condition on its total, use concavity of the minimum in the two probabilities and monotonicity of $`B_l(y)`$ in $l$ under addition of independent noise. The rest of $Z$ adds more independent noise.

Add a list of $k$ independent fair bits with weights $x^iy$ from the indicated range, repetitions allowed. At fixed indices the entropy increase per bit is at most $`(1-\Pr(T\ge m) B_m(y))\ln2`$ by (5). Indeed the two output laws given that bit have a common part of at least the stated overlap, on which no information need be given about the bit. On the remaining part even disclosing the bit costs only $\ln2$. Each earlier bit contributes independent noise. If $E$ is the entropy of the added sum alone then the enlarged sum has entropy at least $E$ by conditioning on $Z$. Hence

~~~math
             k\Pr(T\ge m) B_m(y)\ln2
                     \le q(V(t)+1+\ln(t+1))+k\ln2-E.                \tag{6}
~~~

Take $q=2$, $t=m$ and use $k=r$ sites with distinct binary sums. Then $E=r\ln2$. For each $0\le j\le m-1$ we have

~~~math
       \frac{\Pr(T=m+j)}{\Pr(T=m-1-j)}
                =\prod_{l=1}^j(1-l^2/m^2)^{-1}\ge1 .
~~~

This gives $\Pr(T\ge m)\ge1/2$, proving (1).

For (3) we can first assume $n\sigma\gg n/\ln^4(2n)$. Indeed at primes, or for units of degree at most $n$, the [degree lower bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives $\gamma\gg1/\ln^3(2n)$. We can increase $\sigma$ to at least $1/\ln^4(2n)$, which only strengthens the conclusion. For units of degree greater than $n$ the original powers are linearly independent over the rationals. Any nonzero translation between possible readings forces at least one prescribed index to be present on one side of the matching, by uniqueness of the count difference. Hence $`b_m\le m/n=o(1)`$ in that case.

Take $t=m+n^{2/3}$. Since $m=O(n)$, Chebyshev gives $\Pr(T\ge m)=1-o(1)$ and $`V(t)\le V_m+n^{2/3}\ln n=V_m+o(n\sigma)`$ by the entropy cost of a single draw. For fixed $q$ we can use

~~~math
       k=\lfloor(q-1)n\sigma/\ln2\rfloor,\qquad E\ge k\ln2-o(n\sigma).
~~~

Indeed use the [sampling theorem (1)](entropy-from-any-fixed-number-of-choices-at-a-random-power.md#the-sampling-theorem) for two fair letters at width $(q-1)n$ and select one realization satisfying the bound. Scaling by $y$ preserves entropy. To justify this width at primes, the proof there takes a base width $N$ and uses the scalar estimate (3) there through $q' N$ for arbitrarily large fixed integers $q'$. At $N=(q-1)n$ this estimate follows from the same statement at $N=n$ with repetition factor $q'(q-1)$, with exactly the same normalization of its error. The remaining comparison and sampling steps use only that scalar estimate, $\sigma\to0$ and $N\sigma\to\infty$.

Now (6) gives $`b_m\le(q/(q-1))V_m/(n\sigma)+o(1)`$ when the ratio on the right is bounded. Ratios above one are trivial in (3). Let $q$ increase after taking the limit to conclude (3).

## Exchanges of any length and an exact second moment

Fix $y\ne0$. An exchange is a pair $A,B$ of nonnegative integer vectors of length $n$, with equal coordinate sums $1\le k\le m$, satisfying

~~~math
                      \sum_i(B_i-A_i)x^i=y.
~~~

Draw an exchange from any probability law $\nu$, allowing $k$ to vary. To each side add the counts of **the same** $m-k$ independent uniform indices. This realizes the prescribed change with two words after ordering each side uniformly. Their marginals may be far from uniform. We quantify precisely the effect of this bias.

Write $`(s)_a=s(s-1)\cdots(s-a+1)`$, including $`(s)_0=1`$. Let $N$ be the count vector of an ordinary uniform word of length $m$. The density of the planted left count vector relative to this law at $N$ for fixed $A$ is

~~~math
                 L_A(N)=\frac{n^k}{(m)_k}\prod_i(N_i)_{A_i}.
~~~

This follows immediately by dividing multinomial probabilities. Define

~~~math
          J(\nu)=\mathbb E_N\left[
          (\mathbb E_\nu L_A(N))^2+(\mathbb E_\nu L_B(N))^2\right].
~~~

Then with $1/\infty=0$ and zero terms when either mass vanishes,

~~~math
   \boxed{\displaystyle
    \frac{1}{\inf_\nu J(\nu)}
       =\sum_z\frac{\mu_m(z)\mu_m(z-y)}{\mu_m(z)+\mu_m(z-y)}
       \in[B_m(y)/2,B_m(y)].}                                       \tag{7}
~~~

Indeed let $R$ be the law of the planted right sum. The left sum then has law $R$ translated by $-y$. Taking conditional means of the two densities given the respective sums bounds $J(\nu)$ below by

~~~math
                   \sum_z R(z)^2
                        \left(\frac1{\mu_m(z)}+\frac1{\mu_m(z-y)}\right)
~~~

on the common support. Its minimum over $R$ is the reciprocal of the displayed sum in (7) by Cauchy–Schwarz. Take $R$ proportional to the summands there. Draw $z$ from this law and on each side draw the ordinary count vector conditional on its required sum $z-y$ or $z$. This gives exchanges with $k=m$ and densities already constant on each fiber, attaining equality. The empty support case is immediate. The interval in (7) uses the elementary comparison of $ab/(a+b)$ with $\min(a,b)$.

Shorter exchanges give upper bounds on $\inf J$ via their intersections alone. For two independent samples $(A,B),(A',B')$ from $\nu$ write $k,k'$ for their lengths. At fixed vectors,

~~~math
       \mathbb E_N L_A(N)L_{A'}(N)
        =\sum_{T\le A,A'}
          \frac{n^{|T|}(m)_{k+k'-|T|}}{(m)_k(m)_{k'}}
              \prod_i\binom{A_i}{T_i}\binom{A'_i}{T_i}T_i! .        \tag{8}
~~~

Here $`|T|`$ is the coordinate sum. Indeed the two ordered lists of slots carrying index $i$ may share $`T_i`$ slots, in the number of ways shown. The remaining product of falling factorials has multinomial expectation $`(m)_{k+k'-|T|}/n^{k+k'-|T|}`$. The same formula applies to $B,B'$.

## A weighted cover of all short exchanges

For this application allow the sides of an exchange to be any two sets, identified with their binary vectors, with $k\le m/2$. Put $\eta=m/(2n)$. In (8) the scalar coefficient at $T$ is at most $`\eta^{-|T|}`$, since

~~~math
        \frac{(m)_{k+k'-|T|}}{(m)_k(m)_{k'}}
               \le\frac{(m)_{k'-|T|}}{(m)_{k'}}\le (2/m)^{|T|}.
~~~

Define the following minimum over laws on short set exchanges.

~~~math
   D_y=\min_\nu\mathbb E_{\nu\otimes\nu}
       \left[(1+1/\eta)^{|A\cap A'|}
            +(1+1/\eta)^{|B\cap B'|}-2\right].
~~~

The minimum is infinite for an empty family. For any such $\nu$ its cost here plus two dominates $J(\nu)$. It follows that

~~~math
                         B_m(y)\ge\frac1{2+D_y}.                    \tag{9}
~~~

There is an equivalent description of $`1/D_y`$ requiring no probability law. Choose nonnegative weights $`a_T,b_T`$ on nonempty sets $T$ of positions, so that for every short set exchange

~~~math
              \sum_{\varnothing\ne T\subseteq A}a_T+
              \sum_{\varnothing\ne T\subseteq B}b_T\ge1.
~~~

Then

~~~math
     \boxed{\displaystyle
           \frac1{D_y}
               =\min_{a,b}\sum_{T\ne\varnothing}
                             \eta^{|T|}(a_T^2+b_T^2).}               \tag{10}
~~~

Indeed map each exchange to the vector with left and right coordinates $`\eta^{-|T|/2}\mathbf1_{\{T\subseteq A\}}`$ and $`\eta^{-|T|/2}\mathbf1_{\{T\subseteq B\}}`$. By the binomial formula $`D_y`$ is the minimum squared norm on the convex hull. The minimizing vector $v$ has scalar product at least $`D_y`$ with every vertex, by differentiating along each segment from $v$. Thus $`v/D_y`$ after multiplying each coordinate by $`\eta^{-|T|/2}`$ gives a feasible cover with the asserted cost. Conversely pairing any cover rescaled by $`\eta^{|T|/2}`$ with $v$ proves the lower bound by Cauchy–Schwarz. For an empty family the zero cover suffices.

At the prime inputs of (2), use $m=\lceil S^2/n\rceil$. If $\delta\to0$, then for **each** $y\ne0$ there are weights covering all its short exchanges with cost $O(\delta L^2)$ by (2), (9) and (10). On the other hand at $y=x-1$ there is always the exchange $`\{0\},\{1\}`$ once $m\ge2$. It forces cost at least $\eta/2$. Consequently a **fixed positive lower bound** on the minimum in (10) for this single target is equivalent to uniform exponential growth. One may equally ask for such a lower bound for at least one nonzero target at each input.

One sufficient condition for the desired lower bound is a probability law on exchanges of sizes at most $k\le m/2$ for which both sides satisfy

~~~math
                \Pr(T\subseteq A),\ \Pr(T\subseteq B)
                           \le (C\eta/k)^{|T|}
                 \qquad(T\ne\varnothing)
~~~

with an absolute $C$. Indeed given $A$, the conditional mean of $`(1+1/\eta)^{|A\cap A'|}`$ is at most $(1+C/k)^k\le e^C$ by expansion over subsets, and similarly on the right. This bounds $`D_y`$ by $2e^C-2$. Bounding the two intersection moments directly would also suffice. These requirements remain open. The lower bound $\eta/2$ forced by the singleton exchange is only of order $\delta^2$ at the stated prime inputs.
