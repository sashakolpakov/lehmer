# The largest conjugate and binary forms used at most twice

## A bound for arbitrary signed pairs

Let $\alpha$ be a nontorsion algebraic unit. Set

~~~math
     H=\ln M(\alpha),\qquad
     h=\max_{z\text{ conjugate to }\alpha}\ln |z| .
~~~

Take $m$ disjoint pairs of nonnegative positions $`a_i<b_i`$, with arbitrary $`\sigma_i=\pm1`$. Choose bits $`B_i`$ uniformly subject to $q$ independent affine binary equations. For $h\to0$ we have, uniformly in all these choices,

~~~math
 \boxed{\displaystyle
 -\ln\max_y\Pr\left(\sum_i B_i(\alpha^{b_i}+\sigma_i\alpha^{a_i})=y\right)
      \ \ge\ (1/3-o(1))h(m-4q)_+.}                                  \tag{1}
~~~

Only one conjugate is needed. Even if a coefficient at that conjugate nearly cancels, its modulus is at least a fraction $1-e^{-h}$ of the larger power. Many coefficients can therefore lie in the same range of magnitudes. We count the gains from all of them by an antichain argument.

The [projection estimate (1)](the-exceptional-distances-of-a-signed-matching.md#a-lower-bound-uniform-over-disjoint-pairs) gives the separate lower bound $`(1-o(1))H^{3/2}(m-4q)_+`$ as $H\to0$. In particular the larger of the two bounds always applies in this limit.

## Reducing to independent variables

Let $`v_i`$ be the power-basis column of $`\alpha^{b_i}+\sigma_i\alpha^{a_i}`$. By [selection at exponent four](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#finding-the-sites-on-which-the-checks-are-spread-out) and [Fourier inversion](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#fourier-inversion-on-the-affine-space) there is a set $J$ of size at least $`(m-4q)_+`$ for which the peak in (1) is at most

~~~math
  \int\prod_{i\in J}\exp\big(-(1-\cos\theta_i)/16\big)\,dt,\qquad
          \theta_i=2\pi v_i^{\mathsf T}t .
~~~

Here $t$ is Haar uniform on the torus of dimension $\deg\alpha$. The selection only uses the checks. Converting bits to signs preserves the peak, and multiplication by four preserves Haar probability. Convexity on $0\le u\le2$ gives $e^{-u/16}\le1-\beta u/2$ with $\beta=1-e^{-1/8}$.

Fix a conjugate $z$ with $`|z|=e^h`$ and put $`w_i=z^{b_i}+\sigma_i z^{a_i}`$. It follows by expanding the product of these linear upper bounds that the peak is at most

~~~math
             \Pr\left(\sum_{i\in J} X_i w_i=0\right),\qquad
  \Pr(X_i=1)=\Pr(X_i=-1)=\beta/4,\qquad \Pr(X_i=0)=1-\beta/2 ,
~~~

with independent variables. Indeed the integral selects zero sums of the integer columns and evaluation at a conjugate preserves all equalities. Below we bound every target. We may discard any variables at the price of conditioning on them.

## Windows of larger endpoints

Write $L=\ln(1/h)$. Use the integer lengths

~~~math
    W=\left\lceil\frac{\sqrt L}{h}\right\rceil,\qquad
    P=W+\left\lceil\frac{3L/2+2\ln L}{h}\right\rceil .
~~~

Choose an integer shift $r$ so that retaining the pairs with $`b_i`$ in

~~~math
             [t_j,t_j+W),\quad t_j=r+jP,\quad j\in\mathbb Z
~~~

keeps at least $`|J|W/P`$ pairs. This follows by averaging over $r$ modulo $P$. Write $`k_j`$ for the retained count in window $j$, $`Z_j`$ for its random sum and $`u_j=h e^{h t_j}`$. The $`b_i`$ are distinct, so $`k_j\le W`$. Negative window starts are allowed.

For every occupied window and every complex number $v$ we claim

~~~math
              \Pr(|Z_j-v|\le u_j/4)
                   \le p_j=\min(1-c,C/\sqrt{k_j})                  \tag{2}
~~~

for absolute $c>0$ and $C\ge1$. Indeed

~~~math
          (1-e^{-h})e^{h b_i}\le |w_i|\le 2 e^{h b_i}.
~~~

Choose the real or imaginary axis seeing at least half the coefficients with absolute projection at least $`(1-e^{-h})e^{h t_j}/\sqrt2>u_j/3`$ for small $h$. Condition on the other variables. Each chosen coefficient is active independently with probability $\beta/2$, then has a fair sign. Reverse signs to make the projections positive. For any fixed active set, the choices of positive signs meeting the interval of length $`u_j/2`$ form an antichain, since adding one positive sign increases the projection by more than $`2u_j/3`$. With $l$ active entries, such a family has at most $\binom l{\lfloor l/2\rfloor}$ members by counting intersections with a uniformly ordered maximal chain. Dividing by $2^l$ gives $O((1+l)^{-1/2})$. Averaging over the binomial count gives the second bound in (2), for example by Chebyshev at half its mean. For the first bound condition on all but one chosen coefficient. Its two nonzero signs cannot both work.

## Accounting for the smaller windows

Call an occupied window $j$ exceptional if $`|Z_j|>u_{j+1}/8`$. Uniformly in $j$,

~~~math
         \Pr(j\text{ exceptional})\le \rho=4e^{-c_1 L^4}.
~~~

Indeed the sum of squared moduli there is $`O(e^{2h(t_j+W)}/h)`$ by a geometric series. The ratio of the squared threshold to this bound is at least a constant times $h^3 e^{2h(P-W)}\ge L^4$. Apply the exponential moment bound on the two axes, using $`\mathbb E e^{s X_i y}\le e^{s^2 y^2/2}`$ for real $s,y$. Also, deterministically,

~~~math
       \sum_{\ell\le j-2}|Z_\ell|
           \ll h^{-1}e^{h(t_j-2P+W)}=o(u_j).
~~~

Fix the exact set $F$ of exceptional windows. Reveal the occupied windows in decreasing order. If the total is a prescribed target, then at $j$ outside $F\cup(F+1)$ the sum $`Z_j`$ must lie within $`u_j/4`$ of that target minus the already exposed sum. In fact the next smaller window costs at most $`u_j/8`$ and all earlier ones together at most $`u_j/8`$. Test this necessary condition at cost $`p_j`$. At $j\in F$ test only exceptionality, at cost $\rho$. Skip all remaining tests. We bound the probability of passing the tests under the original product law, so independence applies at each step.

If there are $B$ occupied windows, summing over $F$ bounds the peak by

~~~math
      \sum_F \rho^{|F|}\prod_{\substack{j\text{ occupied}
                                \\ j\notin F\cup(F+1)}} p_j
        \le (1+C_2 W\rho)^B\prod_{j\text{ occupied}}p_j .
~~~

Each exception removes at most two factors, each at least a constant times $W^{-1/2}$. Uniformly for $`1\le k_j\le W`$,

~~~math
         -\ln p_j\ge (k_j/W)(\tfrac12\ln W-O(1)).
~~~

This follows from (2) for bounded $`k_j`$ and the decrease of $(\tfrac12\ln k-\ln C)/k$ beyond a fixed threshold. Since $`B\le\sum k_j`$ and $W\rho=o(h)$, the negative log peak is at least

~~~math
    \left(\frac{\tfrac12\ln W-O(1)}{W}-o(h)\right)\sum_j k_j
       \ \ge\ (1/3-o(1))h |J| .
~~~

Here $\ln W\sim L$ and $P\sim 3L/(2h)$. This proves (1).

## From pairs to affine spaces above one third

Take the first $n$ positions and the ordinary reading $`Y(b)=\sum_{i<n}b_i\alpha^i`$. Write a uniform affine word as $`b_i=\ell_i(z)+c_i`$ in binary arithmetic, with $z$ uniform in a binary vector space. Let $r$ be the rank of the distinct nonzero forms occurring **once or twice**, ignoring the constants. For $H\to0$,

~~~math
       \boxed{\displaystyle
           \mathsf H(Y(b))\gg (r/n)^3 n\max\{h,H^{3/2}\}.}           \tag{3}
~~~

Here $\mathsf H$ denotes Shannon entropy in nats. If the affine space has dimension $m$, then $r\ge m-n/3$, since there are at most $n/3$ forms occurring at least three times.

To see this, group equal nonzero forms in the signing $`\sum_i(-1)^{b_i}\alpha^i`$. Constant forms may be subtracted. Each group has a single sign variable multiplying a fixed signed sum of powers. Either the singleton groups or the two-site groups have rank $`b_*\ge r/2`$. If $r=0$ there is nothing to prove. Select $`b_*`$ independent forms of this type. Apply the [linear map selection](pairwise-independent-bits-in-ordinary-subset-sums.md#selecting-linear-forms-with-one-character-average) to the list of groups with $`\delta=b_*/n`$. The argument only uses that there are at most $n$ groups and no other group repeats a selected form. It keeps $b'$ selected groups and $q'$ others with

~~~math
                 b'-4q'\gg\delta^{3/2}n .
~~~

Condition on the $q'$ other signs. The $b'$ signs are uniform subject to at most $q'$ affine binary equations, since before conditioning they were independent. For pairs, (1) and the projection estimate bound the conditional entropy from below by a constant times $`(b'-4q')\max\{h,H^{3/2}\}`$. For singletons the [ordinary signing bound (7)](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#simultaneous-powers-and-derivatives) gives $(1-o(1))(b'-4q')H$. Reversing individual signs or switching between signs and bits does not affect these bounds.

The [character average (4)](pairwise-independent-bits-in-ordinary-subset-sums.md#recovering-the-selected-sum-from-ordinary-sums) recovers the selected group sum from $O(\delta^{-3/2})$ translates of the original signing. The formula also holds over the number field by binary character orthogonality. Each translate has entropy $\mathsf H(Y(b))$. The entropy bound for a tuple gives (3).

The [alignment bound (1)](aligning-two-copies-of-an-arbitrary-signed-matching.md#a-power-gain-without-a-hypothesis-on-the-distances) improves (3) on a finite interval. With $\theta=r/n$ one may include a third term,

~~~math
       \mathsf H(Y(b))\gg
       \theta^3 n\max\left\{ h,\ H^{3/2},
           \ H\left(\frac{H^2\theta^{3/2}}{\ln(1/H)}\right)^{4/17}
                         \right\}.                                   \tag{4}
~~~

Indeed the effective number of pairs after conditioning is at least $b'-4q'\gg \theta^{3/2}n$. Substituting this in the alignment bound before taking the character average gives the extra term. The singleton estimate again suffices on its own.

At [retained near-minimizers](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors) of vanishing rate, binary equality at $x$ and at the lifted unit agrees, and the unrestricted log support $S$ satisfies $S\sim nH$. Thus (3) and (4) apply to the original prime-field sums. If one conjugate contributes a fixed positive share of $H$, every affine space of dimension at least $(1/3+\epsilon)n$ retains $`\gg_\epsilon S`$ entropy, with the constant also depending on that share. This includes Salem lifts, for which $h=H$. Conversely entropy $o(S)$ above this dimension forces $h/H\to0$ and hence an unbounded number of expanding conjugates. The bound in (3) still allows that possibility and gives no absolute lower bound on $S/n$ by itself.
