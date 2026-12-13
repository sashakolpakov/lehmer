# A dissociated product of two conjugate slow multipliers

Let $u$ be a nontorsion algebraic unit of degree $d$ and put $H=\log M(u)$. Suppose its distinct conjugates have no quotient that is a root of unity. At bounded $H$ and sufficiently large $d$ there exist two conjugates whose product $\gamma$ distinguishes **every** finite binary word. Thus a single scalar reading $F(\gamma)$ determines all the coefficients of a binary polynomial $F$ of known width. The choice comes from a conjugacy orbit of at least

```math
                     c\,\frac{d^2}{H^2(\log(3d))^{26}}
```

distinct products. This works with any number of expanding conjugates. It also gives a prime-group test for the full Lehmer conjecture in which the two input multipliers have exactly the same binary collisions and their product has none.

## Choosing a product with large degree and large height

Let $G$ be the Galois group of the splitting field. Represent each conjugate $u_i$ by the real vector $v_i(\sigma)=\log|\sigma u_i|$ for $\sigma\in G$. Use the normalized average pairing on $G$. The vectors have sum zero and $`\|v_i\|_1=2H/d`$. They are distinct by Kronecker's theorem applied to quotients of units. Choose a real functional with coefficient sup norm at most one taking a value at least $H/d$ at some $v_i$, with pairwise distinct scores on all $v_j$. To do this start from the signs of the entries of $v_i$, shrink slightly and perturb off finitely many hyperplanes. Order the scores $t_1>t_2>\cdots>t_d$.

Let $\gamma=u_1u_2$ for the top two. Since the scores sum to zero, $t_2\ge-t_1/(d-1)$. For $d>2$ it follows that

```math
         h(\gamma)=\tfrac12\|v_1+v_2\|_1
                   \ge\frac{d-2}{2(d-1)}\frac{H}{d},
```

where $h$ is the absolute logarithmic Weil height. The top two cannot be multiplicatively dependent: their distinct vectors have the same nonzero norm, and opposite vectors would have sum of scores zero. The unordered top pair represents its vector sum uniquely among unordered pairs of distinct conjugates, because its sum of scores is strictly maximal. In particular every automorphism fixing $\gamma$ permutes these two conjugates.

Put $N=[\mathbb Q(u_1,u_2):\mathbb Q(u_1)]$ and $D=[\mathbb Q(\gamma):\mathbb Q]$. The ordered pair has $dN$ conjugates, so $dN/2\le D\le dN\le d^2$. Pontreau's two-height bound for multiplicatively independent algebraic numbers gives

```math
       (H/d)^2=h(u_1)h(u_2)
          \ge\frac{(2\cdot10^{-21})^2}{dN(\log(3dN))^{26}} .
```

Together these estimates prove the orbit count and

```math
                   \log M(\gamma)=D h(\gamma)
                         \gg \frac{d}{H(\log(3d))^{26}} .              \tag{1}
```

The constants are absolute. In particular, for fixed $H\le B$ the lower bound in (1) eventually exceeds $\tfrac12(1+\log(D+1))$. [Pontreau, Corollary I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3)

## From Mahler measure to exact binary support

If a degree-$`D`$ algebraic unit $z$ admits a nonzero signed word $U(z)=0$, divide off the initial monomial and normalize the constant coefficient to one. For $0<r<1$, Jensen's formula and the coefficient square-sum bound give

```math
 \log M(z)+D\log r\ \le\!
 \sum_{U(\theta)=0,\ |\theta|\lt r}\log(r/|\theta|)
              < -\tfrac12\log(1-r^2).
```

For the left inequality retain the contracting conjugates of $z$, replace their contributions by the positive parts and use that their negative log moduli sum to $\log M(z)$. For the strict upper inequality the polynomial has finite length, so its coefficient square sum at radius $r$ is strictly smaller than the infinite geometric series. Taking $r^2=D/(D+1)$ gives the necessary condition

```math
      \log M(z)<\tfrac12\big[(D+1)\log(D+1)-D\log D\big]
                         \le\tfrac12(1+\log(D+1)).
```

This contradicts (1) for the chosen product at large degree, proving exact injectivity at every width.

The same ordering gives a chain. For $2\le s\le d/2$ the set of the first $s$ conjugates uniquely maximizes the score among $s$-subsets. Its product $\gamma_s$ has $h(\gamma_s)\ge(t_1/2)(d-s)/(d-1)$. An automorphism fixing the product must preserve the subset, so an orbit of such subsets contains at least $dN/[s(s-1)]$ members. Since $D/\log(e(D+1))$ increases for $D\ge1$, the preceding Jensen argument gives injectivity simultaneously at the successive products for

```math
     2\le s\le \min\!\left(d/2,\ c\sqrt{d/[H(\log(3d))^{27}]}\right)
```

with sufficiently small absolute $c$, at sufficiently large $d$ for a fixed cap on $H$. The lower bound on the degree used here is at most $d^2$, even if the actual degree of a later product is larger.

## When every independent pair works

There is also an obstruction for a specified pair $u_i,u_j$. Set $N=[\mathbb Q(u_i,u_j):\mathbb Q(u_i)]$, $B_N=((N+1)\log(N+1)-N\log N)/2$, and $a=\max_k|\log|u_k||$. If $u_i u_j$ admits a signed collision then
```math
                                Na < H+B_N .                              \tag{2}
```
To prove this, invert all the conjugates if needed and send $u_i$ by an embedding to a conjugate of modulus $e^{-a}$. Inversion preserves collisions by reversal. Holding that conjugate fixed, the images $\theta$ of $u_j$ give $N$ distinct product roots of the signed word. The sum of the positive log moduli of the $\theta$ is at most $H$. Therefore their total contribution to Jensen's formula at radius $r$ is at least $N(a+\log r)-H$, using the positive part at each root. Take $r^2=N/(N+1)$ and apply the same finite Parseval bound as above. This proves (2).

Suppose the pair is multiplicatively independent and $H\le B$. Pontreau's bound gives $N\gg d/[H^2(\log(3d))^{26}]$. Consequently a collision at even one such mixed product forces **every** conjugate into the annulus
```math
                    |\log|u_k||\ll_B H^2 (\log(3d))^{27}/d .
```
For example, if $H$ is bounded and at most $d^{1-\eta}$ conjugates are expanding, for fixed $\eta>0$, the largest expanding log modulus is at least $H/d^{1-\eta}$. For all sufficiently large $d$ this contradicts the annulus estimate. Hence in this range every independent product has full binary support. The same reasoning applies with contracting conjugates in place of expanding ones.

## The finite cyclic test

Write $S_n(x)$ for the binary subset sums at $x$ in $\mathbb F_p$, $m=\lfloor(\log_2p)/2\rfloor$ and $b=\lfloor\sqrt m\rfloor$. Call a pair of distinct nonzero residues eligible if both have multiplicative order greater than $p^{1/3}$ and satisfy the following two finite conditions.

* For every pair of width-$`m`$ binary words $F,G$, the equality $F(x)=G(x)$ holds exactly when $F(y)=G(y)$.
* At $xy$ all $2^m$ width-$`m`$ binary sums are distinct.

Lehmer's conjecture is equivalent to a fixed positive lower bound on $b^{-1}\log|S_b(x)|$ for every eligible pair at all sufficiently large primes. Requiring the test only on a density-one set of primes gives the same equivalence. Both conditions and the target inequality use only arithmetic in $\mathbb F_p$.

If the gap holds, already a single high-order residue passes the short-prefix bound. Indeed if such rates tended to zero, a nonzero signed prefix collision would give a marked irreducible monic unit factor, of degree at most $b$ and measure at most $\sqrt b$. The order cutoff rules out roots of unity. A nonzero native signed difference at width $b$ has absolute norm at most $b^b(\sqrt b)^b<p$ for large $p$, so the native binary partition agrees with the one at the residue. The finite binary fiber estimate then forces the native log measure to tend to zero. [Prefix lifting and fiber bound](recovering-roots-in-a-number-field-from-two-ordinary-counts-at-one-prime.md#a-model-valid-at-this-prime)

Conversely, if Lehmer fails, one may choose nontorsion units $u$ with $H\to0$ whose distinct conjugates have no torsion quotient. Take the product of the elements in each class of conjugates modulo roots of unity. Transitivity gives equal class sizes, the class products are distinct modulo torsion and their positive log moduli sum to the original $H$. The degrees of the resulting sources tend to infinity by finiteness of bounded-degree unit polynomials of bounded measure.

Fix one such source of sufficiently large degree and $H<\log2$. On primes splitting completely in the normal closure all its conjugates reduce at a common place. Each of them has the same native partition through $m$, and the norm bound $m^d e^{(m-1)H}<p$ transfers it to every reduction for sufficiently large $p$. Their short-prefix support has log size at most $bH+O_u(\log b)$ by the native embedding box. The selected pair products distinguish all native words. For the finite transfer, there are at most $O(Y^{\log_2(3)/2})$ signed words through the largest width $m$ on a dyad $Y<p\le2Y$. A nonzero value at a fixed product has log absolute norm $O_u(\log Y)$, hence only $O_u(1)$ prime divisors in that dyad. Discarding these primes costs $o(Y/\log Y)$ over the finitely many products. The same density-zero exclusion using the norms of $u^j-1$ for $j\le(2Y)^{1/3}$ ensures the high order of every input. Finally, finitely many primes divide differences of distinct native conjugates or pair products. Thus on a positive proportion of every sufficiently large dyad there are at least $dN/2$ distinct fully dissociated products, all from inputs with the very same binary partitions. The prime threshold and the proportion can depend on the fixed source. [Power-stable descent](one-prescribed-power-of-a-slope-of-the-ordinary-subset-sum-grid.md#ordinary-witnesses-in-the-fixed-size-window)

There is a version using only the full logarithmic width. Lehmer's conjecture is equivalent to the existence of $c>0$ and a density-one set of primes on which every eligible pair satisfies
```math
                              |S_m(x)|\ge e^{cm}.
```
The counterexample direction just proved applies at $m$ itself by the same native box bound. Here is the direct density-one argument in the other direction. Assume log measures of nontorsion units are at least $`H_*>0`$. On a dyad $Y<p\le2Y$ there are at most two widths $m$. If $|S_m(x)|<e^{cm}$, there is a signed prefix collision on at most $k=\lceil cm/\log2\rceil+1$ positions. There are at most $O(k3^k)$ possible marked irreducible factors $P$, each a monic unit factor of degree at most $k$ and measure at most $\sqrt k$. High order excludes cyclotomy. For two independent fair words their collision probability at $x$ is at least $e^{-cm}$ by Cauchy–Schwarz. Their native collision probability at a root of $P$ is at most $`e^{-m I(H_*)}`$ by the finite largest-atom estimate.

For a fixed $P$ and any nonzero native difference, its integral norm is at most $m^k(\sqrt k)^m$. Thus for each word pair whose difference is nonzero natively, only $O(\log(2m))$ primes in the dyad can kill the difference at any marked root. Average over word pairs. For $`c<I(H_*)/2`$ each bad prime for this $P$ consumes at least $e^{-cm}/2$ of this summed probability. The total number of bad primes is at most $O(k3^k e^{cm}\log(2m))=o(Y/\log Y)$ on choosing $c$ also sufficiently small absolutely. This proves the same-width implication, even for the single high-order input before imposing the pair conditions. The restriction to eligible pairs enters in the converse.

For this counterexample construction one may strengthen the first condition to equality of the vanishing tests for every width-$`m`$ integral polynomial with coefficients of magnitude at most $\exp(\sqrt{\log p})$. At each fixed source the norm bound gains only $d\sqrt{\log p}=o(\log p)$ in its logarithm. Thus even this stronger additive agreement leaves the same finite criterion for the conjecture. The uniform exponential lower bound on the ordinary input sums is open.

For Salem sources the separate positive and negative powers have only one contracting or expanding real conjugate. Every product from two distinct reciprocal pairs has full binary support in sufficiently large degree at bounded measure, and at the specific degree-ten Lehmer number the same conclusion has an explicit certificate. [Mixed Salem products](every-mixed-product-of-two-lehmer-conjugates-separates-binary-words.md)
