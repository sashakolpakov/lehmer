# A square root bound for matches at ordinary binary cuts

We prove at every prime a lower bound within a logarithmic factor of the inverse square root of the block length. It improves the elementary $2/m$ in the [matching test](a-power-saving-test-using-only-matches-between-binary-subsets.md). The point is to charge the uncertainty of a projected prefix only when a dimension is lost. The entropy spent on any one projection is consequently small compared with its dimension, even when exact lifting of all the binary relations is unavailable.

## Statement

Take an odd prime $p$, $n=\lceil\log_2 p\rceil$, and $y\ne0$ in $\mathbb F_p$ of order at least $n$. Put $N=n+1$. Take the ordered list $v_i=y^{N-i}$ for $1\le i\le N$. Use independent signed digits $\xi_i$ with probabilities $1/4,1/2,1/4$ at $-1,0,1$. Condition on a return $\sum_i v_i\xi_i=0$ and denote this law by $\mathbb Q$. Set $X_i=\sum_{j\le i}v_j\xi_j$. Write

~~~math
  m_{i-1}=\mathcal L_{\mathbb Q}(X_{i-1}/v_i\mid \xi_i=0),
        \qquad w_i=\frac{\mathbb Q(\xi_i=0)}
                                {\sum_{j=1}^N\mathbb Q(\xi_j=0)}.
~~~

Let $\mathcal T(\mu,a)$ denote total variation distance to translation by $a$. For $m\ge1$ and an independent difference $a$ of two fair binary subset sums on the first $m$ powers starting at one, put

~~~math
 \begin{aligned}
     D(m)&=\sum_i w_i\max_{0\le j\lt m}\mathcal T(m_{i-1},y^j),
     &J(m)&=1-\sum_i w_i\mathbb E_a\mathcal T(m_{i-1},a).
 \end{aligned}
~~~

These are exactly the fractions defined by integer matches in the cited test, since $1-\mathcal T$ is the sum of the smaller masses in each pair of bins.

**Theorem.** Write $D=D(1)$. With absolute constants,

~~~math
 \boxed{\begin{aligned}
        ND^2&\gg 1,
        \\ J(m)&\ge 1/8-C D\sqrt{m\ln(2/D)}\qquad(1\le m\le N/8).
 \end{aligned}}                                                       \tag{1}
~~~

In particular, at every eligible prime, uniformly for all $m\ge1$,

~~~math
               \boxed{\displaystyle
                   J(m)+D(m)\gg\frac1{\sqrt{m\ln(2m)}} .}            \tag{2}
~~~

Indeed if $m>N/8$ use $D(m)\ge D$ and the first line. Otherwise either $D\ge1/m$ so that $\ln(2/D)\le\ln(2m)$, or $D\sqrt{\ln(2/D)}\le m^{-1}\sqrt{\ln(2m)}$. The second line proves (2) for large $m$, and the elementary bound covers bounded lengths, with $J(1)\ge1/2$.

## The entropy of a return and its linear forms

Write $R$ for the unconditioned return probability. Let $h_i^+$ be the mean relative entropy of the conditional digit law under $\mathbb Q$ given its past, relative to the original law. Define $h_i^-$ using the future. The return chain rules and the [one-bit comparison (1)](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-finite-inequality) give

~~~math
 \begin{gathered}
   1/2\le\mathbb Q(\xi_i=0)\le1,\qquad
                1/(2N)\le w_i\le2/N,
     \\ \sum_i h_i^+=\sum_i h_i^-=-\ln R\ll ND,
             \qquad S=\ln|\{\text{binary sums on the list}\}|\ll ND .
 \end{gathered}                                                       \tag{3}
~~~

Indeed the probability of zero is at least half since the omitted sum has its maximum at zero by autocorrelation. The loss of the square root overlap is bounded by total variation. Also $D\ge1/(2N)$ since the first cut has a point mass. We may assume $D$ sufficiently small whenever necessary below, since (1) otherwise holds by increasing the constants.

For each vector $a\in\mathbb R^N$ we have the exponential moment bound

~~~math
             \mathbb E_{\mathbb Q}\exp(a\cdot\xi)
                    \le\prod_i\cosh(a_i)\le e^{\|a\|^2/2}.             \tag{4}
~~~

In Fourier inversion for the numerator before division by $R$, each factor has modulus $\cos^2(\pi r v_i/p)+\sinh^2(a_i/2)$ at frequency $r$. Expand after taking absolute values. Replacing the factors at a set $I$ by their constant additions leaves a Fourier average of the other cosines squared equal to the return probability with $I$ omitted. That probability is at most $`2^{|I|}R`$ by forcing zero digits in $I$. Thus the ratio is at most $\prod_i(1+2\sinh^2(a_i/2))$, proving (4). The same proof works on any sublist conditioned to return, in particular with a digit omitted.

## Projecting the prefixes

For the first $i$ positions let $\Lambda_i$ be the integer kernel of the modular reading. Write $B_t(i)$ for the minimum of

~~~math
             (i-\mathop{\mathrm{rank}}M)t+\ln\det M,\qquad
                               M\subseteq\Lambda_i,
~~~

using Euclidean covolumes in the spans and determinant one for the zero lattice. Take a fixed large absolute $\tau$, chosen below. Use the greatest-rank minimizer $M_i$ at this threshold, of codimension $k_i$. Let $P_i$ denote orthogonal projection off its real span and set

~~~math
      \Gamma_i=P_i\Lambda_i,\qquad
       \alpha_i=\|P_i e_i\|,\qquad
       Y_i=P_i(\xi_1,\ldots,\xi_i),\qquad Y_0=0 .
~~~

Use $\alpha_i'$ for the same endpoint norm on the reversed list. The kernels of equal-length intervals agree after reindexing, since the multiplier is invertible.

We use the [lattice comparisons](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs). Every rank-$`r`$ orthogonal quotient of $M_i$ by a primitive sublattice has determinant at most $e^{\tau r}$. Every rank-$`r`$ sublattice of $\Gamma_i$ has determinant at least $e^{\tau r}$. These follow by comparing with the smaller lattice and with the extension by the lifted sublattice, respectively. The latter inequality is strict at positive rank by the rule at ties. In particular adding sites or increasing the threshold preserves inclusion of the minimizing lattices, using zero padding. Indeed projecting the first minimizer off the second would otherwise contract a quotient into a nonzero sublattice violating the strict inequality. The second minimizer is primitive in its kernel by optimality.

Therefore $\alpha_i,\alpha_i'$ are nonincreasing by padding at the front. Both ends will be needed to bound $k_i$. With $f_i=\max(\alpha_i,\alpha_i')$ we have

~~~math
                    k_i=\sum_{j=1}^i\|P_i e_j\|^2
                                \le i f_{\lceil i/2\rceil}^2 .        \tag{5}
~~~

Indeed every position is an endpoint of an interval of length at least $\lceil i/2\rceil$.

Put $u=\ln\sqrt2$. By the [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and (3), $B_u(i)\le48 S\ll ND$ for every $i$. Hence $B_\tau(i)\le(\tau/u)B_u(i)\ll_\tau ND$ for $\tau\ge u$. For all $i>C_0 ND$ with $C_0$ sufficiently large and absolute, the minimizer at $u$ is nonzero. It uses both ends since shifting inside the interval toward a missing end would put another translate in the same lattice by inclusion, contrary to the extreme active position. Its last coordinate maps onto $\mathbb Z$, since the rank-one quotient by its kernel has length at most $e^u\lt 2$. By inclusion this holds for $M_i$ also. In particular $k_i\le k_{i-1}$ in this range.

## The entropy that is lost under projection

Write $\mathsf H$ for Shannon entropy in nats. We use the following elementary consequence of the [stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice).

Suppose $V$ is an orthogonal projection of a subvector of $\xi$ under $\mathbb Q$. Suppose a discrete observation $U$ locates $V$ in one translate of a fixed lattice $\Gamma$ of rank $r$ for which $e^{-\tau}\Gamma$ has all sublattice determinants at least one. Then

~~~math
                  \mathsf H(V\mid U)\le \eta r,
                        \qquad \eta=C e^{-c e^{2\tau}}.              \tag{6}
~~~

To prove this, take a copy $V'$ independent conditional on $U$ and put $Z=V-V'\in\Gamma$. Then $\mathsf H(V\mid U)=\mathsf H(Z\mid U,V')\le\mathsf H(Z)$. By Cauchy–Schwarz and (4), $`\mathbb E\exp(a\cdot Z)\le e^{2\|a\|^2}`$. In particular $`\Pr(Z=z)\le e^{-\|z\|^2/8}`$ by taking $a=z/4$. Hence with $`T=\sum_{z\in\Gamma}e^{-\|z\|^2/16}`$,

~~~math
       \tfrac1{16}\mathbb E\|Z\|^2
            \le\ln\mathbb E e^{\|Z\|^2/16}\le \ln T,\qquad
       \mathsf H(Z)\le\ln T+\tfrac1{16}\mathbb E\|Z\|^2 .
~~~

The last inequality is the entropy bound against the normalized Gaussian weights. The cited stable estimate gives $\ln T\ll r e^{-c e^{2\tau}}$ after rescaling. This proves (6).

Define

~~~math
        A_i=\mathsf H(Y_i\mid X_i),\qquad
             I_i=\mathsf I(\xi_i;Y_i\mid X_i)
~~~

under the return law. In particular $A_i\le\eta k_i$ by (6) with $\Gamma_i$. We claim

~~~math
                  \sum_{i=l+1}^{N} I_i\le\eta k_l
                         \qquad (l\ge C_0 ND).                      \tag{7}
~~~

The projection $Y_i$ is determined by $Y_{i-1},\xi_i$, since $M_{i-1}$ pads into $M_i$. Also $\mathsf H(Y_{i-1}\mid X_i,\xi_i)=A_{i-1}$. Indeed $X_i,\xi_i$ determine $X_{i-1}$ and, given that prefix reading, the past is independent of all remaining digits even under the return. The chain rule now gives

~~~math
        I_i=A_i-A_{i-1}+
                  \mathsf H(Y_{i-1}\mid Y_i,\xi_i,X_i).
~~~

For $i>l$, the ambiguity in $Y_{i-1}$ in the last term lies in the intersection of $\Gamma_{i-1}$ with the kernel of the map $z\mapsto P_i(z,0)$ on $`\mathop{\mathrm{im}}P_{i-1}`$. That map is onto $`\mathop{\mathrm{im}}P_i`$, since a row of $M_i$ with last coefficient one expresses $P_i e_i$ using the previous columns. Thus this lattice has rank at most $k_{i-1}-k_i$ and inherits the same determinant bounds. By (6) its charge is at most $\eta(k_{i-1}-k_i)$. Telescoping proves (7).

## Transferring a match to the projected reading

Put $D_i=\mathcal T(m_{i-1},1)$. For each $i$ we have

~~~math
               \alpha_i\le C(D_i+h_i^++\sqrt{I_i}) .                \tag{8}
~~~

Here $C$ is independent of $\tau$. To see this, use the law of $Y_i$ given $\xi_i=0$. Under this law the projection uses just the earlier digits and (4) applies by omission. Its total variation distance to translation by $P_i e_i$ is at least $c\alpha_i$. Indeed project onto the unit vector along this displacement when it is nonzero. The scalar second moment is at most one by (4), so the characteristic function at argument one in radians has real part at least $1/2$. Translation multiplies it by $e^{\mathrm i\alpha_i}$ and $0\le\alpha_i\le1$.

For the upper bound work in the original, unscaled reading, writing $v=v_i$. Let $a(x)$ be the unconditioned probability of prefix value $x$ strictly before $i$, and $b(x)$ the unconditioned probability of remaining suffix value $-x$ strictly after $i$. Write $Z=\sum_x a(x)b(x)$ and $m(x)=a(x)b(x)/Z$ temporarily for the unscaled omitted law. Thus $R\le Z\le2R$. Let $Q_x$ be the law of $P_i(\xi_{\lt i},0)$ given the earlier reading $x$ under the independent law. Terms with zero mass can be ignored.

Compare the joint omitted law of the reading and projection with its translation by $(v,P_i e_i)$. The cost in total variation of matching the reading marginals is $D_i$. At reading $x+v$ the remaining cost is bounded by

~~~math
    \min\{m(x),m(x+v)\}\,
           \mathop{\mathrm{TV}}(Q_x+P_i e_i,Q_{x+v}),                   \tag{9}
~~~

where addition to a law denotes translation. These two laws are exactly the conditional laws of $Y_i$ under $\mathbb Q$ given $X_i=x+v$ with $\xi_i=1,0$, respectively.

The exceptional $x$ with $b(x+v)\lt b(x)/2$ have total $m$-mass $O(h_i^+)$. Indeed the ratio of forward conditional probabilities for digits $1,0$ there is below $1/4$, while the reference ratio is $1/2$. Thus relative entropy is bounded below by an absolute positive constant. The true prefix law dominates $m/2$ by conditioning on a zero digit. On the other $x$, the minimum in (9) is at most eight times **each** of

~~~math
     \mathbb Q(X_i=x+v,\xi_i=1)=a(x)b(x+v)/(4R),\qquad
     \mathbb Q(X_i=x+v,\xi_i=0)=a(x+v)b(x+v)/(2R).
~~~

Compare the two laws through $\mathcal L_{\mathbb Q}(Y_i\mid X_i=x+v)$, use Pinsker's inequality and average. The conditional relative entropies with these weights sum to at most $I_i$. This bounds (9) summed over the remaining $x$ by $O(\sqrt{I_i})$. Forgetting the reading can only decrease total variation, proving (8).

## The endpoint norm and the determinant increase

Reversing the list leaves $D$ unchanged, since on an omitted return the prefix in reverse order equals the negative of the original prefix after scaling by the omitted weight. The weights are also preserved. Sum (8) over $l\lt i\le2l$ and use (3), (5), (7) and monotonicity in both orders. For $C_0ND\le l\le N/2$ this gives

~~~math
            f_{2l}\le C ND/l + C\sqrt{\eta}\, f_{\lceil l/2\rceil}.
~~~

Choose $\tau$ once so large that the last coefficient is below $1/10$. It follows that

~~~math
            f_i\ll ND/i,\qquad k_i\ll (ND)^2/i .                      \tag{10}
~~~

Indeed for $l=\lfloor i/2\rfloor\ge C_0 ND$ use $f_i\le f_{2l}$ and induction, since $i/\lceil l/2\rceil\le5$ for $l\ge2$. The smaller indices use $f_i\le1$ and $ND\ge1/2$. Now apply (5). Since $B_\tau(N)\ll_\tau ND\lt\ln p$ for sufficiently small $D$, we have $k_N\ge1$, proving $ND^2\gg1$.

Whenever $r\ge C_1ND$ with a sufficiently large absolute $C_1$,

~~~math
               B_\tau(N)-B_\tau(r)\ll (ND)^2/r .                     \tag{11}
~~~

In fact when $k_i=k_{i-1}$ for $i>r$, intersecting $M_i$ with the preceding coordinate space recovers exactly $M_{i-1}$ by inclusion, equal ranks and primitivity in the kernel. Its rank-one quotient has length $1/\sqrt{1-\alpha_i^2}$ since the endpoint coordinate takes all integer values. Thus the increase is at most $C\alpha_i^2$ by (10). At the other indices the increase is at most $\tau$ by padding, and there are at most $k_r$ of them. Sum (10) to prove (11).

## Entropy of the transitions at interior cuts

We will show

~~~math
      \sum_{N/4\le i\le 3N/4}(h_i^++h_i^-)
                              \ll N D^2\ln(2/D).                      \tag{12}
~~~

First, $-\ln R\le B_\tau(N)+C k_N$. Indeed the collision entropy of the ordinary fair binary reading is bounded by its Shannon entropy. Apply the [projected entropy bound](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#upper-entropy-estimate) with $M_N$. In detail, projection off $M_N$ takes the integer lattice onto a lattice of covolume reciprocal to the determinant of the saturation. Adding independent uniform noise in its Voronoi cell costs at most $k_N/12$ in second moment, by projecting the uniform unit cube and taking the shortest representative. The Gaussian entropy bound and the possible index of $M_N$ in its saturation give the asserted upper bound.

Put $q=\lceil C_2\ln(2/D)\rceil$ and $r=\lfloor N/(8q)\rfloor$ for a sufficiently large absolute $C_2$. We may suppose $D$ so small that $r\ge C_1 ND$ and $r\asymp N/q$ by $ND^2\gg1$. Any interval of at least $N/8$ independent signed digits has negative log largest atom of its reading at least

~~~math
                     B_\tau(N)-O(ND^2\ln(2/D)).                      \tag{13}
~~~

Indeed take $q$ consecutive disjoint blocks of length $r$ and discard all other digits. Their characteristic functions differ by permutations of frequencies. With $\Phi_r$ the absolute characteristic function of the binary reading on the first $r$ sites, Fourier inversion and Hölder bound every atom by the uniform frequency average of $\Phi_r^{2q}$.

For clarity, the [Gaussian comparison at large exponent](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#from-a-thinned-lattice-to-the-ordinary-binary-law) at our fixed threshold gives

~~~math
     \ln\mathbb E\Phi_r^{2q}
              \le-\ln\det M_r+O_\tau(k_r+r e^{-c_\tau q}).
~~~

Here are details of the threshold dependence. Write $`\Theta_L(\sigma)=\sum_{z\in L}\exp(-\|z\|^2/(2\sigma^2))`$ and $\sigma^2=q/2$. The cosine comparison and Poisson summation in the cited proof bound the average by

~~~math
           \frac{\Theta_{\Lambda_r}(\sigma)}{\Theta_{\mathbb Z}(\sigma)^r}
              \le\frac{\Theta_{M_r}(\sigma)\Theta_{\Gamma_r}(\sigma)}
                        {\Theta_{\mathbb Z}(\sigma)^r}.
~~~

The inequality sums over projected fibers and centers each Gaussian. The stable estimate used in (6) gives $\Theta_{\Gamma_r}(1)\le C^{k_r}$. Increasing the width to $\sigma\ge1$ costs at most $\sigma^{k_r}$ by Poisson summation. For $M_r$, Poisson summation gives the factor $(\sqrt{2\pi}\sigma)^{r-k_r}/\det M_r$ times $\Theta_{M_r^\vee}(1/(2\pi\sigma))$. Every rank-$`a`$ sublattice of its dual in the span has determinant at least $e^{-\tau a}$ by duality of primitive sublattices with orthogonal quotients. The stable estimate bounds the log of the latter theta sum by $O_\tau(r e^{-c_\tau q})$. Divide by $\Theta_{\mathbb Z}(\sigma)^r\ge(\sqrt{2\pi}\sigma)^r$ as claimed. Equations (10)–(11) give (13) after choosing $C_2$ large enough.

In the forward entropy chain rule the remaining sites after the interior interval in (12) already cost at least (13). Given the past, their law must give the prescribed remaining sum with certainty, and the independent probability of this event is at most the largest atom. The same holds for the initial sites in the reverse chain rule. Subtract from the full cost in (3), using the upper bound above and (10). This proves (12).

## Translating by an entire independent binary difference

Write $\mu_i=\mathcal L_{\mathbb Q}(X_i)$, with the original coordinate weights here. Consider $N/2\le i\le 3N/4$ and $1\le m\le N/8$. Write

~~~math
              E_i=\sum_{j=i-m+1}^i(h_j^++h_j^-).
~~~

On the histories of this block compare two independent-digit laws. One starts at $X_{i-m}$ of law $\mu_{i-m}$ and adds the weighted signed digits to go forward. The other starts at $X_i$ of law $\mu_i$ and subtracts them to go back. A digit list and either endpoint determine the other endpoint. The actual histories under $\mathbb Q$ have relative entropy at most $E_i$ to either law by the respective chain rules. Indeed given the prefix reading, earlier digits add no information about the future, and the reverse statement follows since the total vanishes. Thus the two independent-digit laws are within $C\sqrt{E_i}$ in total variation.

Use the [shared binary word construction](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#sharing-one-binary-word). At each site of the block choose three independent fair bits $B,C,D'$ and make lists $a^-=B-C$, $a^+=D'-C$, independently between sites. Start from $x$ of law $\mu_i$ independent of both lists, go back with $a^-$, and then forward with $a^+$ to reach $x'$. Its displacement is

~~~math
          x'-x=\sum_{j=i-m+1}^i v_j(a_j^+-a_j^-),
~~~

of law $v_i a$. The joint law of $x'$ and both lists differs from the product of $\mu_i$ with the joint list law by at most $2C\sqrt{E_i}$. Indeed replace the backwards experiment on the first list by the forward one at cost at most $C\sqrt{E_i}$, keeping the conditional law of the other list given the first. Now the common starting point is independent of both lists. Replace the forward experiment with the second list by the backward one at the same cost, keeping the first list conditional on the second. The resulting endpoint has the asserted product law. In the original experiment $x$ was independent of both lists, so we have proved

~~~math
                 \mathbb E_a\mathcal T(\mu_i,v_i a)\ll\sqrt{E_i}.
~~~

Conditioning the incoming digit to be zero changes $\mu_i$ in total variation by at most $C\sqrt{h_i^-}$. Its density multiplier is the reverse conditional zero probability divided by its mean, which is at least half. Apply Pinsker's inequality to the reverse digit probabilities and average. After this conditioning and division by $v_i$ we obtain $m_{i-1}$, giving the same estimate up to a constant.

The cuts in this range have combined weight at least $1/8$ for $N$ sufficiently large, since there are at least $\lfloor N/4\rfloor$ such cuts and every zero probability lies in $[1/2,1]$. More explicitly with $k$ cuts their weight is at least $k/(2N-k)$. On averaging over them, (12) yields

~~~math
   J(m)\ge \tfrac18-C\left(\frac1N\sum_{N/2\le i\le 3N/4}E_i\right)^{1/2}
         \ge \tfrac18-C D\sqrt{m\ln(2/D)} .
~~~

Each entropy charge appears at most $m$ times. This proves (1) and completes the argument. The [unequal exponent argument](a-sharp-order-lower-bound-for-matches-of-ordinary-binary-subsets.md) strengthens (2) to the order of the square root test.

## A lifting unit from the endpoint norms

For every sequence with $D\to0$ there are nontorsion algebraic units $\beta$ reducing to the given $y$, with

~~~math
      \boxed{\displaystyle
          \deg\beta\ll ND^2,\qquad
                \ln M(\beta)\le(\pi/4+o(1))D^2.}                     \tag{14}
~~~

Here $M(\beta)$ is the Mahler measure of the minimal polynomial. We obtain the constant by testing the past and future together after projection.

### A polynomial valid at nearly every cut

Fix $0\lt \delta\lt 1/8$. We may increase the threshold $\tau$ in the definition of $M_i$ to any larger fixed value. In this section use the resulting lattices and associated projections throughout. The bounds (10) retain their original constants by inclusion. The small factor $\eta$ in (7) uses the new threshold. The entropy charges are unchanged, and the proof of (12) gives

~~~math
         \sum_{\delta N\le i\le (1-\delta)N}(h_i^++h_i^-)
                         \ll_\delta N D^2\ln(2/D)=o_\delta(ND).
~~~

Indeed in that proof with the original threshold shorten the repeated blocks to $\lfloor\delta N/(8q)\rfloor$ and use segments of length at least $\delta N/2$.

By (10) and monotonicity of the codimension in this range there is an integer $w$ between $(1-\delta/2)N$ and $(1-\delta/4)N$ with $k_w=k_{w+1}$. At these widths $M_i$ is saturated in the ambient integer lattice, since it is primitive in the modular kernel and a nontrivial index in its saturation would be $p$, whereas $\ln\det M_i\ll_\tau ND\lt \ln p$. Use the [consecutive shifts argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Both translates of $M_w$ into width $w+1$ lie in $M_{w+1}$ of one higher rank, and both endpoints of $M_w$ are active. Thus $M_w$ consists of all fitting multiples of a primitive polynomial $F$ of degree $k_w$. Put the coefficient of $X^j$ at distance $j$ from the last position, so $F(y)=0\bmod p$. The end coefficients are units by the endpoint surjectivity at threshold $u$.

The orthogonal quotient by the kernel of the last coordinate has length $1/\sqrt{1-\alpha_w^2}$. Its residual is a polynomial multiple of $F$ over the reals with constant coefficient one. Jensen's inequality and the coefficient two-norm give

~~~math
                H=\ln M(F)\le-\tfrac12\ln(1-\alpha_w^2)\ll D^2 .
~~~

No cyclotomic factor of $F$ can vanish at $y$. Such a factor would have conductor at least the order of $y$, hence at least $n>w$. All the fitting shifts would then annihilate a list of distinct roots of unity. The [cycle bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) contradicts $\ln\det M_w\ll_\tau ND=o(N)$ since the rank is $w-k_w\sim w$. A monic irreducible factor reducing to zero therefore gives the required unit with degree $O(ND^2)$ and log measure at most $H$. We next refine the constant.

### Two fixed coefficient lists

Put $\gamma=e^{-H}$ and $\alpha=\sqrt{1-\gamma^2}$. Let $B$ be the finite Blaschke product with zeros the roots of $F$ in the open disk, counted with multiplicities, normalized to $B(0)=\gamma$. This is possible by the product of the interior root moduli and the unit endpoint coefficients. Its coefficients are real. Define

~~~math
              \sum_{j\ge0}a_j z^j=(1-\gamma B(z))/\alpha .
~~~

Since $B$ has modulus one on the circle,

~~~math
              a_0=\alpha,\qquad \sum_{j\ge0}a_j^2=1,
                         \qquad |a_j|\le\alpha .
~~~

For the last bound, writing $B(z)=\sum b_j z^j$, use $\gamma b_j=-\sum_{l\ge1}b_l b_{l+j}$ for $j>0$. The list $(a_j)$ is orthogonal to every nonnegative shift $z^l F$. Indeed $F/B$ is analytic on the disk with constant term $F(0)/\gamma$, so the inner product of $B$ with $z^lF$ is zero for $l>0$ and $F(0)/\gamma$ for $l=0$. Construct $a_j'$ in exactly this way from the reversed polynomial, with the same $\alpha$.

For $\delta N\le i\le(1-\delta)N$ define under the omitted return at $i$

~~~math
          V_i=\sum_{j=1}^N t_{ij}\xi_j,\qquad
          t_{ij}=\frac1{\sqrt2}
             \begin{cases}
                    a_{i-j}&j\lt i,
                    \\ 0&j=i,
                    \\ -a'_{j-i}&j>i .
             \end{cases}
~~~

Then

~~~math
      \mathcal T(\mathcal L(V_i),\sqrt2\alpha)
         \le D_i+C\big(h_i^++h_i^-+\sqrt{I_i}+\sqrt{I_{N+1-i}'}\big), \tag{15}
~~~

where the prime denotes the reversed list. To see this, keep both projected readings in (9), projecting the prefix and the reversed suffix, each including the zero at position $i$. Given the unscaled prefix $x$ the two laws are independent, since the suffix must equal $-x$. Match $x$ with $x+v_i$ as in (9). The prefix comparison uses the same positive shift as there. The reversed suffix comparison matches $-x$ with $-x-v_i$, using the negative shift and the reverse entropy cost. The exceptional-bin and conditional information estimates are identical with signs exchanged. Total variation between products is at most the sum for each factor, so the marginal cost $D_i$ is paid just once. On each side the corresponding coefficient list, including its entry at distance zero, is a functional of the projection by padding into $M_w$ or its reversal and using the orthogonality just proved. Taking their difference divided by $\sqrt2$ gives $V_i$ and changes by $\sqrt2\alpha$ under this joint shift, proving (15).

### A Gaussian lower bound at the origin

Write $\theta_j=\pi r v_j/p$ using integer representatives, and let $\rho$ on frequencies $r$ be proportional to $\prod_j\cos^2\theta_j$. This product is positive since $p$ is odd. Put

~~~math
        \epsilon_j=\mathbb E_\rho\tan^2\theta_j
                          =2\mathbb Q(\xi_j=0)-1 .
~~~

Indeed the factor $1+\tan^2\theta_j$ removes the cosine squared. By Pinsker and (3), $\sum_j\epsilon_j\ll N\sqrt D$, hence $w_i\ge (1-O(\sqrt D))/N$.

For real $t$ let $\phi_i(t)$ be the characteristic function of $V_i$. Fourier inversion for the omitted return expresses it as a ratio of nonnegative quantities. In particular

~~~math
        \phi_i(t)=\frac1{1+\epsilon_i}\mathbb E_\rho
          \left[\frac1{\cos^2\theta_i}
            \prod_{j\ne i}
              \frac{\cos^2(\theta_j+t t_{ij}/2)}{\cos^2\theta_j}\right].
~~~

Discard the first factor inside the expectation and pair frequencies $r,-r$, using their geometric mean as a lower bound. With $x_j=\sin^2(t t_{ij}/2)$ this gives

~~~math
 \begin{aligned}
   (1+\epsilon_i)\phi_i(t)
       &\ge\mathbb E_\rho\prod_j
                      |1-x_j-x_j\tan^2\theta_j|
       \\ &\ge \prod_j(1-x_j)-\sum_j x_j\epsilon_j .
 \end{aligned}
~~~

The last step keeps the positive parts of the factors and uses that a product of numbers in $[0,1]$ changes by at most the sum of the changes. At fixed $t$, the first product is at least $e^{-t^2/4}-O_t(D^2)$ by Taylor expansion, since $\sum_j t_{ij}^2\le1$ and $`\max_j|t_{ij}|\le\alpha=O(D)`$. The sum of squares down each column is also at most one by the use of the same two lists at all cuts. Thus over the central interval $I=[\delta N,(1-\delta)N]\cap\mathbb Z$,

~~~math
            \frac1{|I|}\sum_{i\in I}\phi_i(t)
                             \ge e^{-t^2/4}-O_t(\sqrt D).             \tag{16}
~~~

Convolve each scalar law with an independent centered normal of fixed standard deviation $s>0$. By Fourier inversion and Fatou's lemma applied to the nonnegative integrands in (16), the lower limit of the average density at zero is at least $1/\sqrt{\pi(1+2s^2)}$. The density derivatives are uniformly bounded in terms of $s$. Testing the smoothed laws on a half-line therefore gives

~~~math
        \frac1{|I|}\sum_{i\in I}\mathcal T(\mathcal L(V_i),\sqrt2\alpha)
              \ge \sqrt2\alpha\left(
                       \frac1{\sqrt{\pi(1+2s^2)}}-o(1)\right).
~~~

Indeed smoothing contracts total variation and the difference on the half-line is the mass of an interval of length $\sqrt2\alpha$ ending at zero.

Average (15) and use (7), (10) from width $\lfloor\delta N/2\rfloor$ in each orientation. The resulting error from the two information terms is at most $`C\sqrt{\eta/\delta}\,D`$, with $C$ independent of the raised threshold. Combining with the interior entropy bound, the weights and $\alpha\sim\sqrt{2H}$ yields

~~~math
      (1+C\sqrt{\eta/\delta}+o(1))D
          \ge (1-2\delta)\frac{2\sqrt H}{\sqrt{\pi(1+2s^2)}}.
~~~

First choose $\delta,s$ small, then raise the fixed threshold to make $\eta/\delta$ small. The resulting degree bound has the same absolute constant for all these choices. Taking the least log measure among the reducing nontorsion units with that degree bound proves (14).
