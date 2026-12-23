# The rank and the common factor from one entropy increment

## A bound using the last bit

At an odd prime $p$ take $x\ne0$ and let $`Y_m`$ be the sum of the first $m$ powers, starting at one, with independent fair binary digits. Write $`A_m`$ for its support, $`H_m`$ for its Shannon entropy in nats, and $`H_0=0`$. Put

~~~math
       a=H_n-H_{n-1},\qquad g=\ln p-H_n,\qquad L=\ln(2/a).
~~~

This $a$ is the mutual information of the first bit and $`Y_n`$. It is positive, since invariance of the other sum under translation by one would give a uniform law on an odd prime cycle from finitely many fair bits. The increments are nonincreasing, since extra independent noise decreases the information about the first bit.

**Theorem.** For all sufficiently small $a$, every integer $K\ge1$ satisfies

~~~math
       \boxed{\displaystyle
             0\le\ln |K A_n|-H_n\ll na\big(L+\ln K\big) .}            \tag{1}
~~~

Here $`K A_n`$ is the sum of $K$ copies, so every digit can range from zero to $K$. No restriction on the order is needed. This removes one logarithm in the [earlier support estimate (2)](../2026-12-22/entropy-and-support-on-longer-words-from-one-endpoint.md#simultaneous-bounds). The relevant rank bound below is $O(na)$ even when $`H_n/(na)`$ is arbitrarily large.

Suppose in addition that $`g\ge C_0 na L`$ for a sufficiently large absolute $`C_0`$. Put $T=g/(na)$. There is a common monic irreducible integer polynomial $P$ with unit constant term and $P(x)=0\bmod p$. For a root $\alpha$ let $d=\deg P$ and $H=\ln M(P)$. Then

~~~math
    \boxed{\begin{aligned}
      d&\le (4+O(\exp(-\exp(cT))))\,na,
      \\ H&\le a(1+C e^{-c/a}) .
    \end{aligned}}                                                       \tag{2}
~~~

On the first $2n$ positions all integer relations with coefficient Euclidean norm at most $\exp(cT)$ agree at $x$ and $\alpha$. For every subset of those positions, the entropy lost on reducing the corresponding sum of fair bits from $\alpha$ to $x$ is at most $Cna\exp(-\exp(cT))$. Constants $c,C>0$ are absolute and $c$ may decrease between displays.

If the order $r$ of $x$ is at least $n$ and $`H_n\le c_0 n`$ for an absolute small $`c_0`$, the unit is nontorsion. In the general case a cyclotomic choice requires $\varphi(r)\le d$. The theorem leaves the possibility of very small increments close to saturation, where the condition on $g$ need not hold.

## Two halves pay for the same projection

For a list of $m$ powers take its relation lattice $`\Lambda_m\subset\mathbb Z^m`$ at $x$. Write

~~~math
    C_v(m)=\min_{M\subseteq\Lambda_m}
                \{\ln\det M+v(m-\mathop{\mathrm{rank}}M)\},
            \qquad k_v(m)=m-\mathop{\mathrm{rank}}M_v(m)
~~~

where $\det$ is covolume in the real span and $`M_v(m)`$ is the greatest-rank minimizer. Use the [nesting of the minimizers](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#one-deletion-and-its-cost) under isometric inclusion and increasing $v$. For all sufficiently large $v$ we claim

~~~math
        \boxed{\displaystyle
          k_v(2n)\le
               \big(4+O(\exp(-c e^{2v}))\big)(H_{2n}-H_n)
                       \le\big(4+O(\exp(-c e^{2v}))\big)na .}         \tag{3}
~~~

Put $`k=k_v(2n)`$ and let $\Pi$ be orthogonal projection off the real span of $`M_v(2n)`$. For the word $B$ of $2n$ bits take $Z=\Pi B$ and $`Y=Y_{2n}`$. The lattice $`\Gamma=\Pi\Lambda_{2n}`$ has rank $k$ and $e^{-v}\Gamma$ is weakly stable. Indeed lifting a rank-$`l`$ sublattice and adjoining $`M_v(2n)`$ shows that its covolume is at least $e^{vl}$. Two words of equal reading have projections in one coset of $\Gamma$. The [entropy loss estimate (6)](../2026-12-22/a-lower-bound-for-every-small-endpoint-deficit.md#entropy-lost-in-reduction) in its actual projected dimension gives

~~~math
       \mathsf H(Z\mid Y)\le
          \ln\sum_{\gamma\in\Gamma}e^{-\|\gamma\|^2/2}
                      \ll k\exp(-c e^{2v}) .                          \tag{4}
~~~

In detail, $Z\bmod\Gamma$ is determined by $Y$. For each coset bound Shannon entropy by the Rényi entropy of order $1/2$, then use Jensen over the cosets. This gives the log of the sum over $\gamma$ of the affinities of the law of $Z$ with its translates by $\gamma$. Exponential tilting in opposite directions and $`\mathbb E\exp\langle t,Z-\mathbb E Z\rangle\le e^{\|t\|^2/8}`$ bound each affinity by $`e^{-\|\gamma\|^2/2}`$. Apply the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). The argument works with any subset of the bits fixed.

Let $D$ be either half of the positions. Then

~~~math
       \frac12\sum_{i\in D}\Pi_{ii}
          \le \sum_{i\in D}\mathsf I(B_i;Z)
          \le \mathsf I(B_D;Z)
          \le H_{2n}-H_n+\mathsf H(Z\mid Y).
~~~

For the first inequality use the centered signs $X=2B-1$. The least squares prediction of $`X_i`$ from $\Pi X$ has squared norm $`\Pi_{ii}`$ by identity covariance. Its conditional mean has at least this second moment. Information in nats is at least half the second moment by the binary entropy formula. The second inequality follows from independence of the bits. For the last one adjoin $Y$ to $Z$ and use $`\mathsf H(Y\mid B_D)=H_n`$, since the other half gives a translated and rescaled copy of $`Y_n`$. Adding over the two halves and using (4) gives

~~~math
                   k/2\le 2(H_{2n}-H_n)+O(k e^{-c e^{2v}}).
~~~

Absorbing the last term proves (3).

## The support bound and the available determinant budget

At a fixed sufficiently large $`v_0`$, the [repetition estimate (4)](../2026-12-22/entropy-and-support-on-longer-words-from-one-endpoint.md#repetition-and-the-dimension-of-the-projection) gives

~~~math
                C_{v_0}(2n)\le H_n+Cna L.                            \tag{5}
~~~

Indeed use all $n-1$ other positions in that estimate, with its $J=a$ and $`h=H_{n-1}`$. The logarithm there is $O(L)$ since $`H_{n-1}\le n\ln2`$. Now $`k=k_{v_0}(2n)\le5na`$ by (3). The [projected cube estimate for repeated sums](../2026-12-22/entropy-and-support-on-longer-words-from-one-endpoint.md#counting-the-longer-words) gives

~~~math
        |K A_n|\le |K A_{2n}|\le
            (\det M_{v_0}(2n))(K+1)^k\sqrt{\binom{2n}{k}} .
~~~

Use (5) and $\ln\binom{2n}{k}\le k\ln(2\mathrm e n/k)$ for $k>0$ to obtain (1). The same argument applies to every width $m\ge2n$ using $`k_{v_0}(m)\le5na`$. In fact the optimizer at $2n$ has positive rank, so each extra site adds at least one rank by including the optimizer and its shift. For example, for $m\ge2n$ the same repetition estimate gives

~~~math
   \ln |K A_m|\le H_n+
       O\left(ma\ln\left(2+\frac{H_n}{ma}\right)
            +na\ln\left(2+\frac{m(K+1)}{na}\right)\right).
~~~

Under the extra hypothesis on $g$ take $`U=c_1 T`$ with $`c_1>0`$ a small absolute constant. Then $`U\ge v_0`$ for sufficiently small $a$. Testing with the old optimizer gives $`C_U(2n)\le C_{v_0}(2n)+5na U`$. At widths from $2n$ through $`2n+k_U(2n)`$ zero padding costs at most another $5na U$. By (5) and the choices of $`C_0,c_1`$, all these costs are strictly below $\ln p$.

## One factor and one rate

The [consecutive-width argument](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field) gives a common irreducible factor $P$ of all rows of $`M_U(2n)`$ with $P(x)=0\bmod p$ and $`d\le k_U(2n)`$. We recall why it applies before any order hypothesis. Throughout the widths just considered, the optimizing lattice is saturated in the integer lattice since any nontrivial saturation index would be $p$. Its codimension is positive and nonincreasing. Two adjacent widths therefore have the same codimension. At the earlier one the span and its shift gain exactly one dimension together. By the [consecutive-shift lemma](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-span-generated-by-consecutive-shifts) it is generated by the fitting shifts of one primitive polynomial, which itself vanishes modulo $p$ by saturation. Its degree is at most that codimension. Select a positive-leading irreducible factor vanishing at $x$. All earlier optimizers at that price are contained in this span after padding.

In particular $P$ divides the rows of $`M_{v_0}(2n)`$. Gram–Schmidt in order of distinct increasing top positions, Jensen and Parseval give

~~~math
        (2n-k)\ln M(P)\le\ln\det M_{v_0}(2n)\le H_n+O(naL).
~~~

Indeed the residual of each basis row is a polynomial multiple of $P$ over the reals with quotient leading coefficient a nonzero integer. Here $`k=k_{v_0}(2n)`$. Since $`H_n\le n\ln2`$ and $k\le5na$, the log measure is strictly below $\ln2$ for small $a$, so both endpoints of $P$ have modulus one. The constant term cannot be zero as $x\ne0$. If $P$ is cyclotomic, its order must be a multiple of $r$ and hence its degree is at least $\varphi(r)$. When $r\ge n$ and $`H_n\le c_0 n`$, this case is impossible. Indeed $`M_{\ln\sqrt2}(n)`$ has cost at most $`48H_n`$ by the [largest atom estimate (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Its padded rows would all vanish on distinct powers of a root of unity, contrary to the [cycle slope bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) since its rank is at least $`n-48H_n/\ln\sqrt2`$.

For any coefficient vector in $`\Lambda_{2n}`$ of length less than $e^U$ the projection off $`M_U(2n)`$ is zero by weak stability. It therefore vanishes at $\alpha$. Reduction gives the converse. The same projection of the binary word determines its reading at $\alpha$, so (4) gives the asserted entropy comparison on every mask.

Finally write $`H_m^*`$ for binary entropy at $\alpha$. By (3)–(4),

~~~math
         H_{2n}^*-H_n^*\le na+O(na\exp(-\exp(cT))).
~~~

Every increment at $\alpha$ is at least $(1-e^{-2H})/2$ by the [linear prediction argument](a-strict-abel-inequality-for-the-information-between-two-bits.md#the-converse-and-the-location-of-the-mass). Hence $H=O(a)$. For $H>0$ the [weighted binary atom bound (1)](weighted-binary-atoms-after-revealing-the-mask.md#a-bound-uniform-in-the-weights) with no erasures gives $`H_m^*/m\ge H(1-C e^{-c/H})`$ at every length $m$, since Shannon entropy dominates the negative logarithm of the largest atom. The increments decrease, so each is at least this bound by taking the limit of the averages. As $`T\ge C_0 L`$, taking $`C_0`$ sufficiently large makes the reduction error at most $O(na e^{-c/a})$. This proves (2), also trivial at $H=0$ for the measure assertion.

In fact, for $H>0$ the dimension term in [the same estimate (2)](weighted-binary-atoms-after-revealing-the-mask.md#a-bound-uniform-in-the-weights) and $d\le5na$ give

~~~math
         H_n\ge nH+d\left(\tfrac12\ln(1/a)-C\right)
                                     -Cna e^{-c/a}.
~~~

Here $\min(n/d,1/H)\gg 1/a$ and (4) applies to the first $n$ bits in the doubled list.

## An endpoint bound below saturation

For $p>2^{n-1}$, $n\le r$ and fixed $\delta>0$, at every input with $`H_n\le(1-\delta)\ln p`$ one has, for large $n$,

~~~math
                    a\gg_\delta
                      \left(\frac{\ln\ln n}{\ln n}\right)^3 .         \tag{6}
~~~

Indeed the hypothesis on $g$ holds for small enough $a$ depending on $\delta$. In the nontorsion case use $`d\le5na<n`$ and the [degree bound](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant). In the cyclotomic case $\varphi(r)\le5na$ gives a stronger lower bound $\gg1/\ln\ln n$. In fact $r\ll n^2$ by $\varphi(r)\ge\sqrt{r/2}$, and $r/\varphi(r)\ll\ln\ln(3r)$ by the usual prime product bound. The square-root inequality follows prime power by prime power, losing a factor $\sqrt2$ only at two.

The use of two halves in (3) separates the rank estimate from the number of copies used to bound the determinant. This is what permits the threshold $U$ to be proportional to the entire entropy deficit divided by $na$.

## What a second factor at the same residue must cost

We can keep the **entire primitive polynomial** $F$ generating the span at the equal-codimension step. In particular $P\mid F$. Write $H(F)=\ln M(F)$. Then (2) holds with $\deg F,H(F)$ in place of $d,H$. This includes repeated factors. For the entropy assertion use the remainder modulo $F$ in $\mathbb Z[X]$. Indeed the Gram–Schmidt argument gives unit endpoints for $F$ itself. Its remainder is determined by the projection and in turn determines the residue. Multiplication by $X$ on remainders is invertible since the constant term is a unit. The entropy comparison (4) and the weighted binary atom bound hold unchanged.

For clarity, the linear estimate for a general monic unit polynomial $D$ follows by projecting the signs off the space of its fitting multiples. Every real polynomial $V$ in this space has coefficient norm at least $`|V(0)|M(D)`$ by Jensen and Parseval applied to $V=DQ$, using $`M(Q)\ge|Q(0)|=|V(0)|`$. Thus the projection of the first coordinate vector **onto** the multiple space has squared norm at most $M(D)^{-2}$. Least squares on the complementary projection gives the entropy increment bound $(1-M(D)^{-2})/2$. This justifies the first step in estimating $H(F)$ without a separability assumption.

Now let $Q$ be any monic integer polynomial with unit constant term and $Q(x)=0\bmod p$. Write $`E_m(Q)`$ for entropy of the ordinary binary polynomial of length $m$ modulo $Q$, and $`a_Q=E_n(Q)-E_{n-1}(Q)`$. Put $`D=\mathop{\mathrm{lcm}}(F,Q)`$ and $Z=\ln M(D)$. We have

~~~math
    \boxed{\begin{aligned}
        \frac{1-e^{-2Z}}2
             &\le a_Q+C a\exp(-\exp(cT)),
        \\ Z(1-C e^{-c/Z})
             &\le a_Q+C a\exp(-\exp(cT))
                                  \qquad(0\lt Z\text{ sufficiently small}).
    \end{aligned}}                                                      \tag{7}
~~~

The pair of remainders modulo $F,Q$ gives exactly the partition modulo $D$, by monic division. Since $Q$ determines the residue, (4) gives

~~~math
      E_{2n}(D)\le E_{2n}(Q)+Cna\exp(-\exp(cT)),
                  \qquad E_n(D)\ge E_n(Q).
~~~

Subtract and use $`E_{2n}(Q)-E_n(Q)\le n a_Q`$ by concavity. The two lower estimates for each increment at $D$ give (7). In particular when $Q$ is irreducible and does not divide $F$, $Z=H(F)+\ln M(Q)$.

**Uniqueness near the minimum.** Suppose $p>2^{n-1}$, $r\ge n$, $`H_n\le 10^{-5} n`$. Let $`h_n`$ be the minimum positive log measure of algebraic units of degree at most $n$ and take any fixed $`0<\delta<1`$. As $`h_n\to0`$, if $`a\le(2-\delta)h_n`$ then $F$ has exactly one nontorsion irreducible factor, with multiplicity one. Moreover the **only possible** monic irreducible nontorsion unit polynomial $Q$ of degree at most $n$ vanishing at $x$ with

~~~math
                           a_Q\le(2-\delta)h_n
~~~

is that same factor. This statement is uniform over the eligible inputs and does not assert that such a $Q$ attains the cutoff.

Indeed $g\gg n$ so $T\gg1/a$. The nontorsion test holds with the displayed constant since $`48\cdot10^{-5}/(1-48\cdot10^{-5}/\ln\sqrt2)<(\ln2)/3`$. The entire $F$ has degree below $n$ and log measure at most $`(2-\delta+o(1))h_n`$. By additivity it has exactly one nontorsion factor counted with multiplicity. For a different $Q$ we have $`Z\ge2h_n`$. The first line of (7) would force $`Z=O(h_n)`$ and the second would give $`2h_n\le (2-\delta+o(1))h_n`$, a contradiction.
