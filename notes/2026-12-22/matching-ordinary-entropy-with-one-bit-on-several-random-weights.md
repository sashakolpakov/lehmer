# Matching ordinary entropy with one bit on several random weights

Let $y$ be **any** nonempty list in a finite abelian group. Take $M$ independent uniform draws from the list. Give each an independent fair bit and reveal the positions. Let $`H_M`$ be the entropy in bits of the resulting sum given the positions, averaged over the positions.

Now use one bit on a weight of the form

~~~math
          y_{i_1}+\sigma_2 y_{i_2}+\cdots+\sigma_s y_{i_s},
~~~

where the positions are independent uniform draws and the signs are independent fair signs. Take $B$ independent such weights, reveal all labels, and again take independent fair bits. Write $`H^{(s)}_B`$ for the mean entropy of the sum given the labels. Repetitions are allowed in both experiments.

## A finite bound

For every $M,s\ge1$ with $`B=\lfloor H_M\rfloor`$ we have

~~~math
     \boxed{\displaystyle
        0\le H_M-H^{(s)}_B
                \le C\left(\frac M s+s^{3/2}M^{3/4}\right).}        \tag{1}
~~~

The constant is absolute. In particular $s=\lceil M^{1/10}\rceil$ gives a loss of $O(M^{9/10})$. If $`H_M`$ is at least a fixed fraction of $M$, then for any fixed relative tolerance a **fixed** number of draws per weight suffices for all sufficiently large $M$.

There is a stronger bound up to the ordinary half-overlap transition. Write $F(M,0)$ for the mean overlap of the ordinary reading after $M$ draws with its translate by a fresh uniform weight, as in the [fixed-count test](following-the-half-bit-transition-while-replacing-ordinary-weights.md#the-moving-test). When $F(M,0)\le1/2$,

~~~math
        \boxed{\displaystyle
            H_M-H^{(s)}_B\le C\left(M e^{-cs}+s^{3/2}M^{3/4}\right)}  \tag{2}
~~~

for absolute $c,C>0$. In particular $O(\ln M)$ draws per weight suffice for a loss of $O(M^{3/4}\ln^{3/2}(2M))$ there. Both statements are about mean Shannon entropy. Neither gives a lower bound on $`H_M/M`$ itself.

## A one-sided estimate at ordinary counts

For a realized list and sampled sum $Z$ write $W$ for the state consisting of these data, $\mu$ for the sum law at the given list and $`C(W)=-\log_2\mu(Z)`$. An additional fresh ordinary test bit $A$ with weight $u$ has information density

~~~math
       T=\log_2\frac{2\mu(Z)}{\mu(Z)+\mu(Z+(2A-1)u)} .
~~~

This is the increment of $C$ on including the test. Equivalently it is one plus the logarithm of the posterior probability of the actual bit. Thus $T\le1$ and $`\Pr(T<1-r)\le 2^{1-r}`$ for $r>0$ by conditioning on the observation. In particular $T$ has uniformly bounded second moment at every fixed list, including after adding other independent noise. Set $U(W)=\mathbb E[T\mid W]$.

First use only ordinary draws. At count $k$ write $`W_k,C_k,U_k`$ for the successive states, surprises and conditional mean increments, coupled by appending independent draws and bits. Write $`J_k=H_{k+1}-H_k=\mathbb E U_k`$. The sequence $`J_k`$ is nonincreasing in $[0,1]$ by data processing. Also

~~~math
                         \mathop{\mathrm{Var}} C_k\ll k.
~~~

Indeed resampling any one position and bit gives a change equal to the difference of two surprise increments on the state omitting that draw. Apply the independent replacement variance inequality and the second moment bound.

The following inequality is useful because we only need an **upper** estimate on the conditional increment. For $`i<k`$,

~~~math
                    U_k\le\mathbb E[U_i\mid W_k].                    \tag{3}
~~~

For a fixed translation $z$, conditional on the later labels and sum, the expectation of $`\mu_i(Z_i+z)/\mu_i(Z_i)`$ is at most $`\mu_k(Z_k+z)/\mu_k(Z_k)`$. Indeed in convolution with the added noise the earlier numerator is restricted to base points of positive earlier mass. Dropping that restriction gives the full later numerator. Apply Jensen to the decreasing convex function $`r\mapsto 1-\log_2(1+r)`$ and average over the fresh position and bit. This proves (3).

For $1\le h\le k$ average (3) over $`k-h\le i<k`$. The average of those $`U_i`$ differs from $`(C_k-C_{k-h})/h`$ by a term of mean square $O(1/h)$ since the centered increments are martingale differences. The latter secant has standard deviation $O(\sqrt k/h)$. Its mean is at most $`J_{k-h}`$. Taking positive parts after conditioning gives

~~~math
             \mathbb E(U_k-J_k)_+\le J_{k-h}-J_k+C\sqrt k/h.
~~~

Consequently for every integer $N\ge1$,

~~~math
                \sum_{k=0}^N\mathbb E(U_k-J_k)_+\ll N^{3/4}.          \tag{4}
~~~

Take $h=\lceil N^{3/4}\rceil$, charge the first $h$ terms trivially and telescope the $J$ differences.

For an ordinary Poisson count $K$ of mean $a$ put $`H(a)=\mathbb E H_K`$, $`J(a)=H'(a)=\mathbb E J_K`$. We will use

~~~math
         \int_0^M \mathbb E(U_K-J(a))_+\, da\ll M^{3/4}.             \tag{5}
~~~

For the comparison with $`J_K`$, integrate each Poisson mass up to $M$ using its integral one on $[0,\infty)$, apply (4) through $2M$ and use the Poisson tail above that. For the remaining comparison it suffices to bound the integrated expected absolute difference of $`J_K`$ and $`J_{K'}`$ for two independent Poisson counts of the same mean. Couple the counts over $a$ by two unit-rate Poisson processes. For a step $`1_{\{k<r\}}`$ with $1\le r\le 2M$ the integral is at most the mean absolute difference between their $`r`$th arrival times, at most $\sqrt{2r}$ by variance. For $r>2M$ use the tail again. Since $`J_k`$ is a constant plus a nonnegative combination of such steps with total coefficient at most one, this costs $O(\sqrt M)$.

## Comparing a mixed state with the ordinary one

Add an independent Poisson number of the signed weights, of mean $b$, to the ordinary experiment of mean $a$. Use $g(a,b)$ for the mean entropy in bits with all labels known and $`j_1,j_s`$ for its partial derivatives in $a,b$. These are the respective mean information increments by Poisson differentiation. Let $W$ denote the full state and retain $`W_K`$ for its ordinary part.

For the fresh ordinary bit let $V$ be its posterior sign mean given the mixed observation including the test and all labels. Define

~~~math
       f(v)=1-h_2((1-v)/2),\qquad P(W)=\mathbb E[f(V)\mid W],
~~~

where $`h_2`$ is binary entropy. Then $0\le P\le1$, $`\mathbb E P=j_1`$. Define $`D=-\partial_a j_1\ge0`$. This is the mean information lost on testing an ordinary bit when one more ordinary bit is added to the noise. For $a>0$,

~~~math
                        D\ll a^{-1/2} .
~~~

Indeed the variation distance between the Poisson count and its unit shift is its largest mass and each conditional information is bounded by one.

The key comparison is

~~~math
          \mathbb E[P(P-J(a))]
            \le \mathbb E(U_K-J(a))_+ + O(a^{-1/4}) .                \tag{6}
~~~

This holds uniformly in $b$. To prove it, let $W'$ be the state after adding the test bit, now included among the ordinary draws. Then

~~~math
                         \mathbb E(P(W')-P(W))^2\ll D .              \tag{7}
~~~

Use a common second fresh bit against the two states. The observation at the larger state is that at the smaller one plus independent noise, with the labels given. The expected divergence of the earlier posterior from the later posterior is $D$ in bits. Binary entropy is Lipschitz in the two square roots of the probabilities since $`-t^2\log_2(t^2)`$ has bounded derivative on $[0,1]$. The sum of the squared differences of the square roots is bounded by relative entropy in nats. Apply conditional Jensen over the common second test to get (7).

Let $`V_0`$ be the posterior sign mean of the first test using just the ordinary observation including that test. Let $`T_0`$ be its information density in this ordinary experiment. The quantity $P(W')$ is measurable at the mixed observation. By convexity of $f$ and the posterior conditional expectation identity,

~~~math
 \begin{aligned}
  \mathbb E P(W)^2
       &=\mathbb E[P(W)f(V)]
       \\ &\le \mathbb E[P(W')f(V_0)]+O(\sqrt D)
       \\ &=\mathbb E[P(W')T_0]+O(\sqrt D)
       \\ &=\mathbb E[P(W)U_K]+O(\sqrt D).
 \end{aligned}
~~~

For the second line, refine the observation by revealing the signed part separately. The test posterior then equals the ordinary one by independence. For the third line, the conditional mean of $`T_0`$ at that refinement equals $`f(V_0)`$. For the last line use (7), Cauchy–Schwarz and the second moment bound on $`T_0`$, then average over the new bit and weight at fixed background. Subtract $J(a)\mathbb E P$ and use $0\le P\le1$ to prove (6).

## One bit shared by many positions

Put $\gamma=\ln2$ and $`L_s(z)=1-(1-\gamma z)^s`$. We claim

~~~math
                 j_s\ge\mathbb E L_s(P)-C s^{3/2}a^{-1/4}.          \tag{8}
~~~

Test $s$ fresh ordinary weights with independent fair bits. Observe the sum and the labels. If we now also reveal the parities of each bit with the first, there remains one fair bit with a signed weight of the specified law, up to a known translation. Thus $`1-j_s`$ is the mean conditional entropy of that bit after both observations.

Given only the sum and the labels, let $p$ be the posterior on the $s$ bits. The parities partition the words into complementary pairs. The entropy remaining after disclosure is at most

~~~math
                        \sum_z\sqrt{p(z)p(\bar z)} .
~~~

This uses $`h_2(u)\le 2\sqrt{u(1-u)}`$ on each pair. The scalar inequality follows by differentiating in $`|1-2u|`$, as in the [posterior variance bound](repeated-directions-and-information-in-a-signed-pair.md#ordinary-powers-at-a-unit).

Replace $p$ by the product of its coordinate marginals. The mean relative entropy cost of this replacement is at most $Cs^2/\sqrt a$. Indeed the divergence from the product equals the sum of the marginal entropies less the joint entropy. By the chain rule it is bounded by the sum of the conditional mutual informations of each bit with all the others given the observation, after averaging. Each is the fresh ordinary information lost by adding $s-1$ more ordinary draws. Shifting the Poisson count by $s-1$ costs at most $(s-1)$ times the bound for one shift. As the displayed affinity is an inner product of two unit square-root vectors, its mean change is $O(s a^{-1/4})$.

For the product law the affinity is the product of the $s$ marginal affinities $`2\sqrt{u_i(1-u_i)}`$. Replace each marginal by the posterior with the other $s-1$ bits disclosed, evaluated on the actual bits. The same conditional mutual information bound gives a mean divergence $O(s/\sqrt a)$ per replacement. Each affinity is Lipschitz in the two square-root coordinates, so the total mean change is $O(s^{3/2}a^{-1/4})$ by telescoping the product. Now each observation subtracts the other test bits, so the resulting factors are independent conditional on $W$ and have mean $\mathbb E[\sqrt{1-V^2}\mid W]$.

Finally $\gamma f(v)\le 1-\sqrt{1-v^2}$ on $[-1,1]$. Both sides are even, vanish at zero and for $v\ge0$ the derivatives satisfy $`\mathop{\mathrm{arctanh}}v\le v/\sqrt{1-v^2}`$. This proves (8).

## Integrating to the ordinary entropy

The function $`L_s(z)/z=\gamma\sum_{i=0}^{s-1}(1-\gamma z)^i`$ on $[0,1]$, extended continuously at zero, is convex and nonincreasing. Use its tangent at $J=J(a)$, multiply by $J P$ and average. The result is

~~~math
        J\,\mathbb E L_s(P)\ge
              L_s(J)j_1-\beta\,\mathbb E[P(P-J)],\qquad
        0\le\beta=L_s(J)/J-L_s'(J)\le\gamma s .
~~~

At zero take the limiting value. Use (6), (8), $`j_1\le J`$ by data processing, and $J\le1$. We obtain

~~~math
       j_1-J j_s\le J(1-\gamma J)^s+
            C s\,\mathbb E(U_K-J)_++ C s^{3/2}a^{-1/4}.              \tag{9}
~~~

Along the curve $b=H(M)-H(a)$ the left side is precisely the derivative of $g(a,H(M)-H(a))$. From $0$ to $M$ the endpoint values are $g(0,H(M))$ and $H(M)$. Integrating (9) using (5) proves

~~~math
 \boxed{\displaystyle
     H_M-H^{(s)}_{\lfloor H_M\rfloor}
          \le\int_0^M J(a)(1-\gamma J(a))^s\,da
                           +C s^{3/2}M^{3/4}.}                       \tag{10}
~~~

Indeed changing one count changes the mean entropy by at most one bit, so $`|H(M)-H_M|\le\sqrt M`$ and changing from a Poisson count of mean $H(M)$ to $`\lfloor H_M\rfloor`$ costs at most $2\sqrt M+1$. Bound $z(1-\gamma z)^s\le 1/(e\gamma s)$ to get (1).

Under the hypothesis of (2), for $k\le M$ we have $`J_k\ge 1-h_2(1/4)>0`$ by monotonicity of overlap and Jensen on the smaller posterior probability. For $a\le M$ a Poisson count of mean $a$ is at most $M$ with probability bounded below absolutely. This follows for integer mean $M$ by summing the masses from $M-\lfloor\sqrt M\rfloor$ through $M$ using Stirling, then by stochastic order for smaller means. Hence $J(a)\gg1$ throughout the integral and (2) follows.

## Consequence at the half crossing

Take the powers $`y_i=x^i`$ of a multiplier of order at least $n$ at an $n$-bit prime, and take $M\ge1$ one less than the first count at which the ordinary mean overlap reaches $1/2$. Put $`\Delta=M-H_M`$ and $`B=\lfloor H_M\rfloor`$. The same proof gives

~~~math
       H^{(s)}_B-H_B
           \ge (1-h_2(1/4))\Delta
                       - C\left(M e^{-cs}+s^{3/2}M^{3/4}\right).    \tag{11}
~~~

Indeed $`H_M-H_B\ge(1-h_2(1/4))(M-B)`$ by the lower bound on $`J_k`$. Thus whenever the ordinary entropy deficit is a fixed positive fraction of $M$, an absolute number of terms per signed weight suffices to give a fixed positive gain per bit at $B$. A [stronger two-position comparison](recovering-a-fixed-fraction-of-the-entropy-deficit-with-signed-pairs.md#the-comparison) gives a gain of at least $\kappa^2\Delta/3-O(M^{3/4})$ at $B$ with $s=2$, where $`\kappa=1-h_2(1/4)`$. The [repeated-position estimate](how-many-signed-pairs-match-the-entropy-of-ordinary-weights.md#a-positive-gain-at-equal-counts-near-half-overlap) permits a smaller saving with just $s=2$ and a sharper error.

If uniform exponential growth fails, the [long inputs at ordinary half overlap](localization-of-the-posterior-for-ordinary-powers.md#at-the-crossings-under-failure-of-uniform-growth) have $M=o(n)$, $M\to\infty$ and $\Delta=o(M)$. In fact the deterministic crossing is asymptotic to $nH/\ln2$ by comparison with Poisson counts on both sides, where $H$ here denotes the positive log Mahler measure. The [sampling theorem](the-entropy-of-samples-with-several-independent-positions.md#the-sampling-law) at this count gives $`H_M\sim M`$. Thus a uniform positive lower bound on $\Delta/M$ at sparse half crossings of the powers would solve the problem. Estimate (11) captures the deficit when it is present. It gives no such lower bound.
