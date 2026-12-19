# Uniform averages of the degree loss over all powers

Let $\alpha$ be a nontorsion algebraic unit of degree $d$. Assume that its minimal polynomial has exponent gcd one and that its log Mahler measure is less than twice the minimum positive log measure among units of degree at most $d$. Write

~~~math
       e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]
                   \quad(q\ge1).
~~~

Let $N$ be the lcm of the finite orders of quotients $\alpha'/\alpha$ for conjugates $\alpha'$ of $\alpha$. The sequence $e_q$ has period $N$. Define

~~~math
          \nu(F)=\frac1N\sum_{q=1}^N F(e_q),\qquad L_M=1+\ln M.
~~~

**Theorem.** For every complex function $F$ on the positive integers, every real $M\ge2$ and every $0\le\delta<1$,

~~~math
 \boxed{\displaystyle
     \left|\frac1M\sum_{q\le M} F(e_q)-\nu(F)\right|
            \ll_\delta \frac{M^{-(1-\delta)/2}}{L_M^{3/2}}
                 \qquad\text{if } |F(t)|\le t^\delta .}               \tag{1}
~~~

For $|F(t)|\le t$ the same difference is $O((1+\ln L_M)/L_M)$. Also

~~~math
      \nu(t\mapsto t)\ll1,\qquad
      \frac1M\sum_{q\le M,\ e_q\ge T}e_q\ll\frac{1+\ln L_T}{L_T}
                  \qquad(T\ge1).                                     \tag{2}
~~~

All constants are independent of the period, the degree and the unit. For bounded tests this controls the entire distribution in total variation. We use both bounded tests and the first moment for [ordinary and joint binary sums](the-same-leading-coefficient-in-the-abel-average-and-the-joint-binary-count.md).

## The primes causing a loss and the primes they force

Use the [group and subgroups in the divisor argument](a-divisor-list-for-all-powers-of-small-log-measure.md#many-degrees-stay-unchanged). Write $K=\mathbb Q(\alpha)$, $E=\mathbb Q(\alpha^N)$. The group $G=\mathrm{Gal}(K/E)$ is abelian. The subgroup $G_q$ fixing $\alpha^q$ has order $e_q$. For $V\le G$ let $b_V$ be the lcm of the orders of $\sigma(\alpha)/\alpha$ for $\sigma\in V$. Then

~~~math
       |V|\mid b_V,\qquad b_V\mid N,\qquad
                      V\le G_q\ \Longleftrightarrow\ b_V\mid q.        \tag{3}
~~~

In particular the period assertion follows. In the [norm argument](a-divisor-list-for-all-powers-of-small-log-measure.md#taking-the-norm) at stride $N$, the integer $u=\gcd(|G|,A)$ equals $|G|$ by the hypothesis on the measure. Thus

~~~math
                 \mu_r\subset E\quad\text{for every prime }r\mid |G|. \tag{4}
~~~

Every odd Sylow subgroup is cyclic. For each odd $r\mid |G|$ take its unique subgroup of order $r$. By [the proof of (8)](a-divisor-list-for-all-powers-of-small-log-measure.md#many-degrees-stay-unchanged) there is a prime $P_r>r$ such that this subgroup acts nontrivially on $\mu_{P_r}\subset K$. Indeed the ratio for a generator has a prime factor of its order different from $r$, and the action on that primary part has order $r$, hence so does its reduction to roots of prime order. In particular $P_r$ divides the lcm in (3) for this subgroup. Fix one such $P_r$ for each $r$. If the Sylow subgroup has order $r^{u_r}$, its action on $\mu_{P_r}$ is faithful, since any nontrivial kernel would contain the subgroup of order $r$. Hence

~~~math
       P_r\nmid |G|,\qquad r^{u_r}\mid P_r-1,\qquad
                      r\mid |V|\ \Longrightarrow\ P_r\mid b_V .        \tag{5}
~~~

The first assertion is the separation supplied by (4). Several $r$ can force the same prime.

The Sylow subgroup at two has a cyclic subgroup $C$ of index at most two, by the [subgroup count](a-divisor-list-for-all-powers-of-small-log-measure.md#one-prime-preserving-almost-every-index). Choose one of largest order $2^{u_2}$. If $u_2\ge2$, its involution is a square and fixes every fourth root of unity in $K$. The two-part of its ratio has order at most two as in that count. Its ratio cannot have order at most two, since $e_2=1$. Thus there is an odd prime $P_2$ on whose roots of prime order the involution acts nontrivially, by telescoping its ratio over the two steps. Formula (5) holds for this $C$ with the last implication requiring $2\mid |V\cap C|$. For $u_2<2$ the entire Sylow subgroup has size at most four and needs no associated prime.

## Expanding a test function

Define $c(V)$ by triangular inversion on the subgroups of $G$,

~~~math
         F(|V|)=\sum_{W\le V}c(W),\qquad
           F(e_q)=\sum_{V\le G}c(V)\mathbf 1_{b_V\mid q}.             \tag{6}
~~~

For $|F(t)|\le t^\delta$, $0\le\delta\le1$, we have

~~~math
                     |c(V)|\le 8\cdot 2^{\omega_{\rm odd}(|V|)}
                                                  |V|^\delta,         \tag{7}
~~~

where $\omega_{\rm odd}$ counts distinct odd prime factors. Indeed, use inclusion and exclusion on the maximal proper subgroups of $V$ to retain just $c(V)$. Their number is one for each odd prime divisor and at most three more at two, since each maximal subgroup is the kernel of a homomorphism to a group of prime order and the rank at two is at most two.

For each odd $r$ use $j_r=v_r(|V|)$, and at two use $j_2=\ln|V\cap C|/\ln2$ when $u_2\ge2$, or zero otherwise. Put $D=\prod_r r^{j_r}$. Then $D\mid |V|$ and $|V|\le4D$. For each list of indices there are only a bounded number of choices for $V$. At two the order of its Sylow subgroup is either $2^{j_2}$ or $2^{j_2+1}$ when $u_2\ge2$. A noncyclic subgroup of a product of a cyclic two-group with a group of order two contains the full second factor and is determined by its order. The cyclic ones number at most three per order.

Group the indices $r$ according to the prime $P=P_r$. For each group with at least one $j_r>0$ put

~~~math
           D_P=\prod_{r:P_r=P}r^{j_r},\quad W_P=P D_P,\qquad
           B_V=\prod_{P:D_P>1}W_P .
~~~

Each $D_P$ divides $P-1$. By (3) and (5), $B_V\mid b_V$ and $|V|\le4D\le4\sqrt{B_V}$. Below we count the terms by $B_V$, which is sometimes much smaller than $b_V$.

## An elementary estimate for pairs of primes

For any $k\ge1$ and $R\ge2$, the number of primes $r\in[R,2R)$ with $kr+1$ also prime is

~~~math
                        \ll \left(\frac{k}{\varphi(k)}\right)^2
                                  \frac{R}{(\ln R)^2}.                \tag{8}
~~~

Here is a short proof to keep the uniformity in $k$ explicit. Take $z=R^{1/16}$ and let $\mathcal A$ consist of the squarefree $d\le z$ coprime to $2k$. Put

~~~math
  f(d)=\prod_{\ell\mid d}(\ell/2),\qquad
  g(d)=\prod_{\ell\mid d}(\ell/2-1),\qquad
  B=\sum_{d\in\mathcal A}1/g(d),
~~~

where products run over prime divisors. Use weights

~~~math
      y_d=\mu(d)/(g(d)B),\qquad
       w_a=f(a)\sum_{d\in\mathcal A:a\mid d}\mu(d/a)y_d .
~~~

Here $\mu$ denotes the Möbius function. Then $w_1=1$, $|w_a|\le z$ and $\sum_{a\in\mathcal A:d\mid a} w_a/f(a)=y_d$. Each counted $r$ contributes one to

~~~math
       \sum_{R\le v<2R}
              \left(\sum_{a\in\mathcal A:a\mid v(kv+1)}w_a\right)^2 .
~~~

For every prime dividing $[a,b]=\mathrm{lcm}(a,b)$ the polynomial has two distinct roots. Hence the displayed sum is

~~~math
     R\sum_{a,b\in\mathcal A}\frac{w_aw_b}{f([a,b])}+O(z^6)
                  =R\sum_{d\in\mathcal A}g(d)y_d^2+O(z^6)
                  =R/B+O(z^6).
~~~

Indeed the error for each pair before weighting is at most $[a,b]\le z^2$. The equality uses $f(\gcd(a,b))=\sum_{d\mid\gcd(a,b)}g(d)$.

Finally $B$ dominates $\sum 1/(ab)$ over $a,b\le\sqrt z$, $ab$ squarefree and coprime to $2k$, by counting ordered factorizations. Without squarefreeness this latter sum is at least $((\varphi(2k)/(2k))\ln\sqrt z)^2$ by splitting off the parts supported on primes of $2k$ from the unrestricted harmonic sum. Requiring squarefreeness removes a fraction at most $3\sum_{\ell\ge3,\ \ell\ {\rm prime}}\ell^{-2}\le 3(1/9+1/6)=5/6$, using the odd integers for the bound and considering $\ell^2\mid a$, $\ell^2\mid b$ and $\ell\mid\gcd(a,b)$. This proves (8). Also

~~~math
               \sum_{k\le X}(k/\varphi(k))^2\ll X,                    \tag{9}
~~~

by expanding into a divisor sum with squarefree coefficients $\prod_{\ell\mid d}((\ell/(\ell-1))^2-1)$. Their sum weighted by $1/d$ converges by the Euler product.

## Counting by the forced divisor

Use either endpoint $\delta=0,1$ and put $s=(1+\delta)/2$. In one nonempty group, sum the weights

~~~math
          \frac{2^{\omega(D_P)}D_P^\delta}{W_P^s}
                \quad\text{over }P,D_P\text{ with } 2^j\le W_P<2^{j+1}.
~~~

Here $\omega$ counts all distinct prime divisors. With $J=1+j$, the sum is

~~~math
           \ll v_j,\qquad
            v_j=\begin{cases}
                J^{-3/2}&\delta=0,
                \\ (1+\ln J)J^{-2}&\delta=1.
             \end{cases}                                             \tag{10}
~~~

To see this, distinguish the smallest selected prime $r$ of $D_P$. Write $k=(P-1)/r$, determined by $r$ since $P=P_r$. First consider $k\ge r$. Since $D_P/r$ divides $k$ there are at most $\tau(k)$ choices, with $2^{\omega(D_P)}\le2\tau(k)$. Also $D_P\le P-1$, $W_P\le P^2$ and $P\le 2k^2$. Even after multiplying the weight by $W_P^{1/40}$, both endpoint sums in this case converge absolutely over all groups. Indeed with $2\tau(k)^2\ll k^{1/10}$ the sum for this $r$ is at most a constant times

~~~math
             k^{1/5} (r^2 k)^{-1/2}\le r^{-13/10}
~~~

at the first endpoint, and is no larger at the second as $D_P\le\sqrt{W_P}$. This gives exponential decay in $j$.

If $k<r$ then $D_P=r$, since any further factor of $D_P/r$ must be at least $r$. Split $k$ into dyadic ranges $K_0\le k<2K_0$. In the given bin $r\asymp R=(2^j/K_0)^{1/2}$ and $\ln(2R)\asymp J$, as $k<r$. The number of choices is

~~~math
             \ll R\min(1/J,K_0/J^2)
~~~

by the elementary prime count in the [divisor proof](a-divisor-list-for-all-powers-of-small-log-measure.md#one-prime-preserving-almost-every-index) and by (8)–(9). The first bound uses that $r$ determines $k$. Each weight is $O(1/(R K_0^s))$. Summing over dyadic $K_0\le J$ and then $K_0>J$ gives (10).

Products of the groups obey the same estimate. More precisely,

~~~math
         \sum_{2^j\le B_V<2^{j+1}}
                   \frac{2^{\omega_{\rm odd}(|V|)}|V|^\delta}{B_V^s}
                                  \ll v_j .                          \tag{11}
~~~

For $l$ nonempty groups, order the groups arbitrarily, drop the restriction of distinct $P$ and divide by $l!$. The sum of their bin indices lies between $j-l$ and $j$. The sequence $v$ is summable and its convolution with itself is bounded by $C v$ by splitting the convolution at the midpoint. Hence the contribution is at most $C_1^l(l+1)^3v_j/l!$ up to an absolute factor, since $v_i\le(l+1)^2 v_j$ for $\max(0,j-l)\le i\le j$. This also accounts for the bounded multiplicity of choices at two and $|V|\le4D$. Sum over $l$, including the empty product at $j=0$. For $0<\delta<1$, (11) holds with $v_j=J^{-3/2}$ simply by $|V|\le4\sqrt{B_V}$ and the first endpoint.

## From the bins to finite averages

The discrepancy in (1) is at most

~~~math
     \sum_V |c(V)|\min(1/M,1/b_V)
            \le \sum_V |c(V)|\min(1/M,1/B_V)
            \ll \sum_{j\ge0} v_j 2^{js}\min(1/M,2^{-j}).              \tag{12}
~~~

Indeed (6) gives one floor in place of the exact mean $1/b_V$, and (7) and (11) apply. For $s<1$ the weights away from $j=\lfloor\log_2 M\rfloor$ decay geometrically on both sides relative to the central weight. This proves (1). For $s=1$ the right tail sums to $O((1+\ln L_M)/L_M)$, proving the endpoint estimate.

Finally apply (6) to $F(t)=t\mathbf1_{t\ge T}$. Its coefficients vanish for $|V|<T$ and all remaining $B_V$ satisfy $B_V\ge T^2/16$. Both its period mean and its average up to $M$ are bounded by $\sum_{B_V\ge T^2/16}|c(V)|/B_V$ by (3). Summing (11) at the second endpoint proves (2).

## Counting powers by their log measure

There is also a uniform counting law with inverted cutoff. Write $t_q=q/e_q$ and $\mu=\nu(t\mapsto t)$. Then for $T\ge2$

~~~math
        \boxed{\displaystyle
             \#\{q\ge1:t_q\le T\}
                 =\mu T+O\left(T\frac{1+\ln L_T}{L_T}\right).}         \tag{13}
~~~

In particular the count is $O(T)$ with an absolute constant. The [integer ratio formula](a-divisor-list-for-all-powers-of-small-log-measure.md#when-the-original-log-measure-is-less-than-twice-the-minimum) says this counts exactly the powers of log measure at most $T$ times the original.

For each possible value $l$ of $e_q$ count occurrences of $e_q=l$ up to $Tl$. Use (6) with the indicator of $l$ and denote its coefficients by $c_l(V)$. Then $\sum_l |c_l(V)|\le8\cdot 2^{\omega_{\rm odd}(|V|)}$ by the very same inclusion and exclusion, since each intersection contributes to just one $l$. Also $c_l(V)=0$ for $l>|V|$. The main terms add to $T\mu$, and the sum of the absolute floor errors is at most

~~~math
     8\sum_V 2^{\omega_{\rm odd}(|V|)}
                       \min(1,T|V|/B_V).
~~~

For $B_V\le T$ use the first bound in the minimum and (11) at $\delta=0$ for a total $O(\sqrt T)$. For $B_V>T$ use the second bound and the tail of (11) at $\delta=1$. This proves (13).
