# Iterating residue class projections inside the optimizing lattice

## Degree control down to any fixed power

Let $\alpha$ be a nontorsion algebraic unit minimizing the number of ordinary binary sums at width $n$ among all nontorsion units. Put

~~~math
 \begin{gathered}
 A_I=\left\{\sum_{i\in B}\alpha^i:B\subseteq I\right\},\qquad
 A=A_{[0,n)},\qquad S=\ln|A|,\qquad s=S/n,\qquad L=\ln(1/s),
 \\ Q=2S-\ln|A+\alpha^n A|,\qquad d=[\mathbb Q(\alpha):\mathbb Q],
 \qquad H=\ln M(\alpha).
 \end{gathered}
~~~

Intervals of sites are integral. Suppose $s\to0$ and

~~~math
            d\ln(2n)=o(S).                                          \tag{1}
~~~

We impose no separate upper bound on the width as a function of $1/s$. Write $K=\mathbb Q(\alpha)$.

Use the [lattice costs and notation of the linear mask construction](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#the-scales). Thus $`M_v`$ is the greatest-rank optimizer in

~~~math
  C(v)=\min_{M\subseteq\Lambda_\alpha(v)}
       \{\ln\det M+u(v-\mathop{\mathrm{rank}}M)\},
       \qquad u=\ln\sqrt2 ,
~~~

where $`\Lambda_\alpha(v)`$ is the integer lattice of relations among the first $v$ powers and determinants are Euclidean covolumes. Write $`k(v)=v-\mathop{\mathrm{rank}}M_v`$.

**Theorem.** Fix $`0<a\le1`$ and put $t=s^a$. For some $\eta>0$ depending only on $a$, for every $v$ with $2Q/t\le v\le n$,

~~~math
                   \boxed{k(v)L\ll s^\eta Q.}                         \tag{2}
~~~

In particular fix **any** $\beta>0$. If $Q/S\ll s^\beta$, some binary mask $I\subseteq[0,n)$ has

~~~math
 \boxed{\begin{aligned}
 |I|&\ll_\beta S,\qquad S-\ln|A_I|\ll_{\beta} s^\delta Q,
 \\ \big|2\ln|A_I|-\ln|A_I+\alpha^n A_I|-Q\big|
                                  &\ll_{\beta}s^\delta Q
 \end{aligned}}                                                       \tag{3}
~~~

for some $\delta>0$ depending only on $\beta$. The small-loss case below also works without (1).

## Inputs at an intermediate width

The [two-block estimates (1) and (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and [monotonicity after subtracting the native log measure](../2026-12-23/a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale) give

~~~math
       1\ll Q,\qquad C(v)\le vs+O(Q)\quad(v\le n),\qquad H\le s.
~~~

Here $H$ is at most the log measure of the full native gcd. The [packing bound](../2026-12-19/a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) gives $S\le nH+d\ln(2n)$, so $H\sim s$. By the [binary count at small measure](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) at length $2n$,

~~~math
                    Q\le2(S-nH)\le2d\ln(2n)=o(S).                    \tag{4}
~~~

Thus $`2Q/t<n`$. There is a width $w\in[Q/t,2Q/t]$ with $k(w)=k(w+1)$. Indeed $`M_v`$ is nonzero throughout this interval and thereafter, by the cost bound, and $k(v)$ is nonincreasing there by the two shift inclusions. It starts at $O(Q)$. At such a $w$ the optimizer is the full lattice of fitting multiples of a monic unit polynomial $G$ of degree $D=k(w)$. As in [the intermediate width estimates (4)](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#the-scales), with $P$ the minimal polynomial of $\alpha$,

~~~math
 \begin{gathered}
  P\mid G,\qquad DL\ll Q,\qquad H_G\ll t,\qquad f_G(w)\ll Q,
              \\ E_G(w)\le E_F(w)+O(tD)\qquad(P\mid F\mid G).
 \end{gathered}                                                       \tag{5}
~~~

Here $`f_F(v)`$ is the log volume of the first $v$ coefficient shifts, $`H_F=\ln M(F)`$ and $`E_F(v)=f_F(v)-vH_F`$.

## A proof of the degree bound at unrestricted indices

First we deduce (2) without a bound on $\ln n$ in terms of $1/s$. Consider

~~~math
  H_{\parallel}(\alpha)=\min\{\ln M(\gamma):
         \gamma\in K,\ \gamma^i=\alpha^l\text{ for integers }i,l\ge1\}.
~~~

Every candidate is a nontorsion algebraic unit of degree at most $d$, since both $\gamma$ and its reciprocal have integral positive powers. Its binary log count at width $n$ is at least $S$ by minimality. Packing and (1) therefore give

~~~math
                    H_{\parallel}(\alpha)
                     \ge s-d\ln(2n)/n\ge s/2 .
~~~

Use the list of exactly $w$ powers at $\alpha$. Let $U$ be the negative logarithm of its collision probability for independent fair binary words and $b=U/w$. The [binary lattice bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives

~~~math
         \ln2\le U\le\ln|A_{[0,w)}|\le2C(w)\ll Q,\qquad
                        0\lt b\ll t=s^a .
~~~

Indeed conditioning on all but the first digit bounds the largest atom by $1/2$, and Cauchy–Schwarz gives the support upper bound on $U$. For the absolute $c>0$ of the [power comparison (1)–(2)](../2026-12-22/a-power-comparison-of-ordinary-and-collision-counts.md#the-two-estimates), we have $\exp(-b^{-c})\le s/2$ for small enough $s$ since $s^{-ac}/L\to\infty$. This verifies its height hypothesis with the algebraic input itself. Take its outer and tested widths **both equal to $w$**, allowed since $w b^{1/4}\le w$. The estimate is at price $\sqrt b$ and increasing the price to $u$ can only decrease the minimizing codimension. Thus

~~~math
                 k(w)\ll b^c U/\ln(1/b)\ll_a s^{ac} Q/L.
~~~

The nonincreasing codimensions from $w$ onward give (2). This proves the rank input for [the mask construction below](#from-distinct-images-to-the-mask) at every index satisfying (1).

## A direct test on the roots of the intermediate polynomial

There is also a structural conclusion about $G$. Among primes $q,r$ in $[t^{-1/4},2t^{-1/4}]$, no root $\gamma$ of $G$ can satisfy $\gamma^r=\alpha^q$ for **different** primes. Under the additional hypothesis $\ln(2n)\ll s^{-C}$, for fixed $C>0$, after discarding $`O_{a,C}(L)`$ primes we also have $\gamma^q=\alpha^q$ only for $\gamma=\alpha$. We give the proof because these exclusions do not follow from the small codimension conclusion alone.

Take primes in $[R,2R]$, $R=t^{-1/4}$. They are $o(n)$ since $S\ge\ln(n+1)$, the latter following from successive additions of nonzero elements of a torsion-free group. By the [marked-root argument](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#powers-at-the-marked-root),

~~~math
            \mathbb Q(\alpha^q)=K,\qquad
                   \alpha\notin K^q                                   \tag{6}
~~~

for each such prime $q$, where $K^q$ denotes the set of $`q`$th powers. That argument uses only minimality, $H\sim s$, $d\ln(2n)=o(S)$ and $q=o(n)$. Its exclusion of a unit of degree at most $d$ and log measure at most $H/2$ follows from packing.

## Images of rows under contractions

Every orthogonal quotient of $`M_v`$ of rank $h$ has determinant at most $e^{uh}$ by comparison with its kernel. Any lattice $T$ with this property contained in $`\Lambda_\alpha(w)`$ lies in $`M_w`$. Indeed if its orthogonal projection off $`M_w`$ has positive rank $h$, its determinant is at most $e^{uh}$ by contraction from the quotient by $`T\cap M_w`$, since $`M_w`$ is saturated. Adjoining $T$ then contradicts optimality or the greatest-rank condition. At zero projected rank use saturation directly.

The same property of all orthogonal quotients passes from a lattice to any lattice image under a real linear contraction. For a primitive sublattice of the image, take its full preimage in the original lattice. The map of orthogonal quotients is onto on the lattices, with equal ranks and operator norm at most one, proving the assertion. We use only maps obtained by selecting coordinates and inserting zeros.

## Different primes cannot meet at a marked image

Suppose $q,r$ are distinct primes in the interval and some root $\gamma$ of $G$ satisfies $\gamma^r=\alpha^q$. By (6), $K\subseteq\mathbb Q(\gamma)$ and $T^r-\alpha^q$ is irreducible over $K$. Otherwise $`e=[K(\gamma):K]<r`$ makes $(\alpha^q)^e$ an $`r`$th power in $K$ by the norm, and $\gcd(qe,r)=1$ contradicts (6). Thus **all** $r$ rotations of $\gamma$ are roots of $G$.

For $`f(T)=\sum c_i T^i`$ in $`M_w`$ and $`0\le b<r`$ put

~~~math
                \mathcal D_b f(T)=\sum_{l\ge0} c_{b+rl}T^{ql}.
~~~

Evaluating $f$ at all the rotations and using Fourier inversion on the $r$ classes gives $`(\mathcal D_b f)(\alpha)=0`$. When these images of a lattice in $`M_w`$ fit in width $w$ and the lattice has the quotient property above, they are again a lattice in $`M_w`$ with that property. In particular this works when $q>r$, even though the degree can increase.

Fix an integer $h>1+4/a$. Begin with $`M_{\lfloor w/2^h\rfloor}`$ padded to width $w$. This is nonzero by the cost bound since $w/Q\to\infty$, and is in $`M_w`$ by nesting. At every step choose $b$ with nonzero image lattice, possible because the residue classes partition the sites. Each application of $`\mathcal D_b`$ at most doubles the width as $`q<2r`$. Therefore we can take $h$ steps inside $`M_w`$.

After $i$ steps all occupied sites of the image lattice are in a **single residue class modulo $q^i$**. Indeed differences of positions surviving the next restriction are divisible by both $q^i$ and $r$, and $`\mathcal D_b`$ multiplies those differences by $q/r$. After $h$ steps remove the common offset and compress by $q^h$. This is an isometry on the occupied coordinates and gives a nonzero lattice of relations for $\alpha^{q^h}$ of determinant at most $e^{u}$ per rank. Hence

~~~math
                         \ln M(\alpha^{q^h})\le u .                   \tag{7}
~~~

For this last implication, order an integral echelon basis by increasing degree and orthogonalize in that order. Each residual is still divisible over the reals by the minimal polynomial, with leading coefficient a nonzero integer. Jensen and Parseval give length at least $M(\alpha^{q^h})$.

On the other hand $q$ does not divide the exponent gcd of $P$ by (6). The [cyclotomic containment (1)–(2)](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md#proof-of-the-containment) gives, for these odd primes,

~~~math
                 \ln M(\alpha^{q^h})\ge \frac{q^h}{q-1} H
                                \gg s^{1-a(h-1)/4}\to\infty,
~~~

contradicting (7). This excludes every such pair, using no upper bound on $\ln n$ in terms of $1/s$.

## Several rotations at their own primes

Now assume additionally $\ln(2n)\ll s^{-C}$. The [abelian subfield bound (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) gives

~~~math
            [K\cap\mathbb Q^{\rm ab}:\mathbb Q]\ll(\ln(2d))^3
                                                  \ll s^{-3C}.
~~~

Discard $`O_C(L)`$ primes so that $K$ is disjoint from the **joint** cyclotomic field of the remaining primes. Indeed start with product $B=1$, and accept a prime $q$ into the product if $`[K(\zeta_{Bq}):K(\zeta_B)]=q-1`$, with $`\zeta_l`$ a primitive $`l`$th root of unity. At each rejection the degree divides $q-1$ and is at most $(q-1)/2$. It can only decrease after further adjunctions. Thus adjoining the rejected primes after the accepted ones loses at least a factor two per rejection compared to the ordinary cyclotomic degree. The total factor lost equals the degree of the intersection of $K$ with that cyclotomic field, proving the bound.

For each subproduct $B$ of the accepted primes,

~~~math
                          [\mathbb Q(\alpha^B):\mathbb Q]=d.          \tag{8}
~~~

Otherwise some distinct conjugate is $`\alpha\zeta_l`$ for a divisor $l>1$ of $B$. By disjointness all $`\alpha\zeta_l^z`$ with $\gcd(z,l)=1$ are conjugates. Take $q\mid l$ and $z=1+c l/q$ with $q\nmid c$ chosen so $q\nmid z$, possible since $q$ is odd and $l$ squarefree. Two distinct conjugates then have the same $`q`$th power, contrary to (6).

Call an accepted prime $q$ bad if $G$ has a root different from $\alpha$ with $`q`$th power $\alpha^q$. Disjointness implies that all the rotations $`\alpha\zeta_q^b`$ are roots. Thus selecting any residue class modulo $q$ in a row of $`M_w`$, setting all other entries to zero, gives a relation at $\alpha$. This is also the map above with $r=q$, followed by translating back to the original class. The quotient property shows that **each selected piece belongs to $`M_w`$**.

Apply these projections successively at all bad primes, retaining a nonzero image at each step. With $B$ their product, a nonzero row remains in a single residue class modulo $B$. Compressing gives a nonzero polynomial vanishing at $\alpha^B$, of degree at most $(w-1)/B$. Consequently (4) and (8) give

~~~math
                   B\le w/d\ll \ln(2n)/t\ll s^{-C-a}.
~~~

Only $`O_{a,C}(1)`$ bad primes occur since $q\ge s^{-a/4}$. After discarding them there remain $m\asymp R/\ln R$ primes. At each marked image $\alpha^q$ the only incoming root and stride are $\alpha$ and $q$. A repeated root still supplies just one entry with its multiplicity.

## From distinct images to the mask

Under this additional hypothesis we get a second proof of (2). Apply [forward decay (1)–(3)](../2026-12-22/forward-decay-with-unequal-widths.md#a-cut-retaining-the-marked-root) with its original stride bound $4t^{-1/4}$, all inputs equal to $G$, size $wt\asymp Q$ and rank exponents $0.04,0.08$. The marked condition follows from the preceding two sections. By (5) and the capped comparison in that theorem the relative error is $O(D/Q)$. As in [the sorted degree argument](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#degree-saving-by-sorting-the-remaining-powers), some rank $b\le t^{-0.08}$ gives factors $`R_q=\gcd(G,V_b(T^q))`$ for the sorted layer $`V_b`$ satisfying

~~~math
              L\sum_q\deg R_q\ll m(D+t^\kappa Q)
~~~

with an absolute $\kappa>0$. The residual sorted list has fewer than $b$ nonconstant layers, each dividing the lcm of the first powered layers. Its degree bound from [successive resultants (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) is $O(\sqrt m Q/L)$ for that lcm, since $w/R\gg Q t^{-3/4}$ and $`f_G(w)\ll Q`$. Hence

~~~math
      L\sum_q \deg(G/R_q)\ll b\sqrt m Q\ll t^{0.03}m Q.
~~~

Adding and absorbing the term $O(mD)$ gives (2) by monotonicity of $k(v)$ after $w$.

For (3) return to (1) alone, using the [unrestricted proof of (2)](#a-proof-of-the-degree-bound-at-unrestricted-indices). If $Q/S\le s^2$ use the [previous sparse binary estimate (1)](../2026-12-23/the-size-of-a-sparse-subset-in-terms-of-the-two-block-loss.md#a-bound-linear-in-the-log-count-at-small-losses) with $\epsilon=1/100$. Otherwise $`n/Q<s^{-3}`$. Choose a finite increasing list of fixed exponents from $\min(\beta/2,1/2)$ through $1$, with successive gaps at most $\beta/2$. At each choose $`w_i`$ as above, and append $n$ after the last width. For every intermediate optimizer, (2) and its proof at the chosen width give

~~~math
          k(w_i)\ln(\mathrm e n/k(w_i))\ll s^\delta Q
~~~

for some common $\delta>0$, since $`n/Q<s^{-3}`$ and $z\ln(\mathrm e n/z)$ is increasing up to $n$.

Keep **all** sites at the first width $`w_1\ll Qs^{-\beta/2}\ll S`$. The log count modulo $`M_{w_1}`$ is at least $`\ln\det M_{w_1}-O(s^\delta Q)`$ by the [initial count estimate](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#starting-the-induction-and-returning-to-the-prime), reducing $\delta$ if necessary. Indeed the ordinary rate at that width is $`O(Q/w_1)`$ by the projected ball bound, so the growing-penalty estimate used there applies.

Apply the [suffix extension (6)](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#enlarging-one-suffix) at every step. For exponent $`a_i`$ the cost is $`O(w_{i+1}s^{a_i})`$, at most $O(Qs^{-\beta/2})$ between intermediate widths and $O(S)$ at the last step. The log determinant terms telescope with total error $O(s^\delta Q)$. Finally the [ternary fiber comparison and largest fiber argument](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#starting-the-induction-and-returning-to-the-prime) apply since $k(n)$ is no larger than the last intermediate codimension. This proves (3), also for every mask maximizing the ordinary count within the resulting size budget.

The result still needs a fixed power saving on $Q/S$ for (3). It does not establish that such a saving holds at every minimum.
