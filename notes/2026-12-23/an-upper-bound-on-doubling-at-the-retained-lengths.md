# An upper bound on doubling at the retained lengths

## The bounds

Take $n=2^j$, $`b=\lceil\log_2 j\rceil`$ and the [minimum and comparisons (1)](doubling-near-the-smallest-ordinary-binary-count.md#a-question-with-integer-comparisons). At an $n$-bit prime and a multiplier $x$ of order at least $n$ write

~~~math
       A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln |A|,\quad s=S/n,
       \qquad K=\ln\frac{|A+A|}{|A|},\quad s_j=2^{-j}\ln C_j .
~~~

Assume $j$ passes the comparisons and $`s_j\to0`$. This last condition holds under failure of uniform exponential growth. Take **any** input with $`|A|^{jb}\le C_j^{jb+1}`$. The argument needs only $`s\le(1+O(1/j))s_j`$ with a fixed implied constant.

**Theorem.** There is a nontorsion algebraic unit $\beta$ reducing to $x$, with degree $d$ and log Mahler measure $H$. The binary and ternary partitions by equality of readings both lift exactly. Put

~~~math
                 X=S-nH,\qquad r=\ln(1/s),\qquad W=Xs^{1/3}/r.
~~~

Uniformly in these inputs,

~~~math
 \boxed{\begin{aligned}
      &0\lt X\ll ns/j,\quad d\ll W,\quad d\ln n=o(n),
      \\ &K=d\ln2+O\left(W/r\right).
 \end{aligned}}                                                       \tag{1}
~~~

In particular $H\sim s$ and $K\ll n s^{4/3}/(j\ln(1/s))$. At $s=O((\ln j/j)^3)$ this is $K=O(n(\ln j)^3/j^5)$, the order of the sufficient bound. The coefficients matter in this range. For larger rates there is also a loss in the order of the bound.

The same result holds for any integer bit length $n$ if we put $`j=\log_2 n`$ and use the corresponding minimum at each integer length $v$. Impose $`(\log_2 v)^3(\ln C_{\log_2 v})/v\ge j^3 s_j`$ for $`n<v\le n^2`$. The proof below uses only lengths $v=2^t n$ with integer $t$ in this range. In this version the [degree bound (4)](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum) holds by precisely the same proof at every integer length.

The key scale for the auxiliary polynomial will be $Xs^{-7/6}$. The estimate of $X$ from the finite comparisons ensures that the Gaussian and rounding argument fits inside the original word at every rate $s\to0$.

## Paying for the initial lift

Use the [full width lift (1) and (2)](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) at $k=\lfloor(\ln2)/(2s)\rfloor$. Let $G$ be the monic gcd of the greatest-rank minimizing lattice at threshold $\ln\sqrt2$ in the modular kernel at width $n$, as in that theorem. Write $`H_F=\ln M(F)`$ for log Mahler measure of a polynomial and $`E_F(w)`$ for the log covolume in the span of its first $w$ shifts minus $`w H_F`$. Initially put $`X_*=S-n H_G`$. The lift gives a unit $\beta$ as above whose minimal polynomial $P$ divides $G$ and

~~~math
         d\ll X_* s^{1/3}/r,\qquad \deg G\ll X_*/r,\qquad
                           E_G(n)\ll X_* .                          \tag{2}
~~~

Here $`X_*>0`$, $`H=H_P\le H_G\le s`$. At $\beta$ the log binary count $`S'_n`$ is $`S+o(X_*)`$, and the minimizing lattice at $\ln\sqrt 2$ is the same. Thus $`S'_n-nH_G\sim X_*`$. By the [two-block estimate (1)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) we have $`2S'_n-S'_{2n}\gg X_*`$. Concatenating blocks of length $2n$ gives an absolute $c>0$ with

~~~math
               \frac{S'_{2^t n}}{2^t n}\le s-c X_*/n
                            \qquad (t\ge1).
~~~

Take the least integer $t$ with $2^t\ge2+d\ln n/(n\sqrt{s})$. We have $t=O(\ln j)$ since $d\ll ns$. At width $v=2^t n$, $d\ln(2d)=o(v)$. The [prime realization argument](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum) therefore applies at this width. Indeed the field cost is $O(d\ln(2d))=o(v)$ and the log cost of excluding orders below $v$ by norms is $O(dv+Hv^2)$. Reduction can only decrease the support size. The retained comparison gives

~~~math
       (j/(j+t))^3 s_j\le s_{j+t}\le s-cX_*/n .
~~~

Hence $`X_*\ll ns t/j`$. In particular

~~~math
         2^t\le4+2d\ln n/(n\sqrt s)\le4+O(t\sqrt s).
~~~

This forces $t=O(1)$, so $`X_*\ll ns/j`$ and $d\ln n=o(n)$. For a ternary word difference nonzero at $\beta$ the log of its absolute norm is at most $nH+d\ln(2n)=o(n)$. This proves exact transfer for both counts.

Every nontorsion algebraic unit of degree at most $n$ has log measure at least $(1-o(1))s$. To see this, consider a unit with measure logarithm $h\le s$. Test it at width $2^{j+t'}$ with $`t'=\lceil 6\log_2 j\rceil`$. Prime realization and [norm packing](../2026-12-22/from-the-first-covering-alphabet-to-a-summable-expansion-bound.md#interpolation-up-to-the-first-norm-obstruction) give

~~~math
         (j/(j+t'))^3 s_j\le s_{j+t'}\le h+O(j^{-5}).
~~~

The error is $O(j^{-5})=o(s)$ by the [degree lower bound (4)](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum), namely $s\gg(\ln j/j)^3$. This test lies in the retained range eventually. This proves the claim. Thus $G=P C$ for a product $C$ of cyclotomic polynomials since a second nontorsion factor would give $`H_G>s`$. Consequently $`X=X_*`$ and $H\sim s$. The [cyclotomic removal estimate (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) now gives

~~~math
                              E_P(n)\ll X .                           \tag{3}
~~~

## Choosing the multiple at a width controlled by the excess

Write $`P(z)=P_0(z^u)`$ with $u$ maximal. Put $\alpha=\beta^u$, $`d_0=d/u`$, $`X_0=X/u`$ and $`W_0=W/u`$. The minimal polynomial of $\alpha$ is $`P_0`$, with degree $`d_0`$ and log measure $H$. For every prime $q$, the power $\alpha^q$ has the same degree $`d_0`$. In fact let $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. If $e=q$, the minimal polynomial of $\alpha^q$ composed with $z^q$ equals $`P_0`$, contrary to maximality. If $`1<e<q`$, take $\xi$ to be the relative norm of $\alpha$, so $\xi^q=(\alpha^q)^e$. Bézout on $e,q$ gives a unit $\zeta\in\mathbb Q(\alpha^q)$ with $\zeta^q=\alpha^q$. It generates this smaller field, so its log measure is $H/e$. This contradicts the preceding lower bound for all degrees at most $n$.

From (3), separating the shifts according to residue modulo $u$ gives $`E_{P_0}(\lfloor n/u\rfloor)\ll X_0`$ by monotonicity and the exact orthogonal sum at multiples of $u$. Set

~~~math
       M=\lceil X_0 s^{-7/6}\rceil,\qquad \lambda=2H .
~~~

We have $`d_0\ll W_0`$ by (2), and $uM\asymp Xs^{-7/6}$ since $`X_0\gg d_0 r s^{-1/3}`$. Also

~~~math
       \frac{u M r^6}{n}\ll\frac{s^{-1/6}r^6}{j}=o(1),              \tag{4}
~~~

using $s\gg(\ln j/j)^3$ and $r=O(\ln j)$.

Use the [consecutive width construction](a-binary-doubling-bound-at-all-small-measures.md#a-stable-multiple-with-an-arbitrary-extra-factor) on $`P_0`$ at widths from $M$ through $2M$, with cost $`\ln\det L+\lambda(w-\mathop{\mathrm{rank}}L)`$ over sublattices of its fitting shifts in width $w$. At $M$ the codimension is at most $`d_0+M/2+O(X_0/H)<3M/4`$. Thus at some $`m_0,m_0+1`$ in this range the codimension stays equal, giving at $`m_0`$ the shift lattice of a primitive multiple $`Q_0=P_0 F`$. Write $a=\deg F$, $`g=m_0-d_0-a`$. Comparing costs with $`P_0`$ gives

~~~math
           E_{Q_0}(g)+Ha+g H_F\le E_{P_0}(m_0-d_0)\ll X_0 .         \tag{5}
~~~

In particular $`a\ll X_0/s`$, $`g\sim m_0`$, and $`H_F\ll s^{7/6}`$. Hence $F$ has unit ends. Up to sign it is a product of cyclotomic polynomials since $`a<n`$ and every nontorsion unit in these degrees has log measure at least $(1-o(1))s$.

## The extra degree

We show

~~~math
                            a\ll W_0/r .                             \tag{6}
~~~

Suppose $a>0$. Set $`Y=E_F(g)`$. Cyclotomic removal applied to (5) gives $`Y\ll X_0`$. The disjoint power bases modulo $F$ give $Y\ge(a/2)\ln\lfloor(g+a)/a\rfloor\gg ar$ since initially $g/a\gg s^{-1/6}$. Thus $`a\ll X_0/r`$ and $\ln(g/a)\ge 7r/6-O(1)$.

We apply the [prime stride estimate and the mixed term](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#the-prime-strides) with

~~~math
      R=s^{-2/3},\quad b'=\lfloor g\sqrt{s}\rfloor,\quad v=g-b',
      \quad Z_0=X_0\frac{\ln R}{R}+d_0 RH .
~~~

These are the needed estimates for the new parameters.

* The [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $`E_F(w)\asymp Y`$ for $b'\le w\le4Rg$ since $\ln(w/a)\asymp\ln(g/a)$. The additive degree error is absorbed by disjoint power bases at $b'$. Likewise $`E_{P_0}(2qv)\ll X_0`$ for $q\in[R,2R]$, by comparison with width $v$, since $`\ln(v/d_0)\gg r`$, $`E_{P_0}(v)\ll X_0`$ and $`d_0\ll X_0`$.
* There are $\gg R/\ln R$ primes $q$ in this interval. The minimal polynomials $`P_q`$ of $\alpha^q$ are of full degree as proved above, and are pairwise coprime because their log measures are $qH$. By the [powered layer bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials), $`E_{P_q}(v)\le E_{P_0}(2qv)+q d_0 H\ll X_0`$. The potential error of the optimizing density for $`P_0`$ at $v$ is $`O(X_0/v)=o(H)`$. Thus the diagonal energy of each pushforward by $q$ is $`O(X_0)`$, while the folded resultant bounds the off-diagonal terms above by $`O(d_0 RH)`$. Their average density has energy $`O(Z_0)`$.
* The auxiliary cyclotomic polynomial with multiplicity at order $l$ equal to that of $F$ at order $ql$ has excess at most $O(Y/q)$ at $v$ by the [cyclotomic comparison (8)](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#the-prime-strides). Its pairing costs $`O(\sqrt{X_0Y/q})=O(\sqrt{Z_0Y})`$. The other pairing uses the average density. Thus the [mixed term (10)](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#a-mixed-term-at-all-the-needed-widths) is bounded below by $`-O(\sqrt{Z_0Y}+a RH+d_0Y/v)`$.

Adding the optimizing density for $F$ at $b'$ to the one for $`P_0`$ at $v$ as in the [degree comparison](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#paying-for-the-extra-degree) gives

~~~math
  E_{Q_0}(g)\ge E_{P_0}(v)+cY
           -O\big(\sqrt{Z_0Y}+a RH+d_0Y/v+d_0+a\big)
~~~

for an absolute $c>0$. Since $ar\ll Y$ and $RH=o(1)$, absorb the terms proportional to $a$ and $Y$ and pay $`O(Z_0)`$ for the square root. By (5) and concavity of the shift excess,

~~~math
 \begin{aligned}
   Y &\ll Z_0+d_0+E_{P_0}(m_0-d_0)-E_{P_0}(v)
     \\ &\ll Z_0+d_0+ X_0(a+b')/v\ll W_0 .
 \end{aligned}
~~~

Indeed $`Z_0\ll X_0 r s^{2/3}+d_0s^{1/3}`$, $`d_0\ll W_0`$ and $(a+b')/v\ll\sqrt s$. This proves (6).

## The final block and projection

Use $`Q(z)=Q_0(z^u)`$, $D=\deg Q=d+ua$ and $`m=u m_0`$. By [optimality and orthogonal sums](a-longer-starting-width-for-doubling-at-small-measure.md#returning-to-all-residues), for the lattice $`T_w`$ of fitting shifts of $Q$ we have

~~~math
     \det L\ge e^{-\lambda h}
        \quad(L\subseteq T_m^\vee\text{ of rank }h),\qquad
          \ln(\det T_{m+1}/\det T_m)\le\lambda .
~~~

Here the dual is in the span. We have $D=O(W)$ and $ua=O(W/r)$. The proof works at every width $N\ge n/2$. In the power basis modulo $Q$, take $`B_N`$ to be the binary support and $Z$ the centered zonotope given by the same columns. Let $\pi$ be reduction modulo $P$, put $\Lambda=\mathbb Z^D\cap\ker\pi$ and write $V(U)$ for the volume of the image of $U$ in $\mathbb R^D/\Lambda$, using ordinary Lebesgue measure on a fundamental domain. We will prove that for each fixed positive integer $l$,

~~~math
           \ln|\pi(l B_N)|=\ln V(lZ)+O_l(W/r).                      \tag{7}
~~~

This estimate also holds with $\Lambda$ any subgroup of $\mathbb Z^D$ when $\pi$ on lattice points denotes the quotient map by that subgroup.

### Volume on the quotient

Write $h$ for the rank of $\Lambda$. We use for real $t\ge1$

~~~math
             t^{D-h}V(Z)\le V(tZ)\le t^D V(Z).                      \tag{8}
~~~

For the lower bound disintegrate along the span of $\Lambda$. Each nonempty section of $Z$ gives a section of $tZ$ above the dilated base point which contains a translate of the original section, by convexity. Thus its image volume on the fiber torus does not decrease, while the base has expanded by $t^{D-h}$. For the upper bound use a fundamental domain $U$ consisting of the vectors whose closest lattice point in the norm with ball $Z$ is zero. Break ties by choosing the lexicographically smallest lattice point in fixed coordinates. This rule commutes with lattice translations. The domain is star shaped at zero by the triangle inequality. Indeed if a lattice point beats zero or ties with higher priority at $x/t$, it does so at $x$. Hence $`V(tZ)=\mathop{\mathrm{vol}}(U\cap tZ)\le t^D\mathop{\mathrm{vol}}(U\cap Z)`$.

For the upper bound in (7) choose a [fundamental cell (5)](near-full-volume-for-binary-readings-of-a-stable-recurrence.md#filling-the-volume-in-logarithmic-size) $`F_0`$ of $\mathbb Z^D$ with

~~~math
          \ln\frac{\mathop{\mathrm{vol}}(Z+tF_0)}{\mathop{\mathrm{vol}}(Z)}
                   \le 2tD^2/N\qquad(t\ge0).
~~~

These cells over distinct classes of $`lB_N`$ are disjoint up to boundaries on the quotient, so their count is at most $`V(lZ+F_0)`$. Set $\eta=1/r$. For a point $x$ of this last image choose a representative $z+f$ with $z\in lZ$, $`f\in F_0`$. For $y$ sampled uniformly in $`\eta Z+F_0`$, the probability that $x-y$ belongs to the image of $(l+\eta)Z$ is at least $`\mathop{\mathrm{vol}}(\eta Z)/\mathop{\mathrm{vol}}(\eta Z+F_0)`$ by taking $y\in f+\eta Z$. Integrating on the quotient gives

~~~math
     V(lZ+F_0)\le V((l+\eta)Z)\exp(2D^2/(N\eta)).
~~~

By (8), the log cost over $V(lZ)$ is $O(D\eta+D^2/(N\eta))=O(W/r)$ since $W/n\ll s^{4/3}/(jr)$.

### Entropy on the quotient

For the lower bound let $`U_0`$ be uniform on a measurable set of representatives inside the translate of $(1-2\eta)lZ$ centered at half the sum of the $l$ copies of the columns. Use one representative of every class in the image, so $`\mathsf h(U_0)=\ln V((1-2\eta)lZ)`$ for differential entropy $\mathsf h$. Such a set can be obtained by intersecting translates of a fixed fundamental domain with the target and taking the first available translate in a countable ordering.

Use the [adjustable final block proof](a-longer-starting-width-for-doubling-at-small-measure.md#a-final-block-with-adjustable-parameters) with $T=r$, final block length $`n_0=\lceil m r^6\rceil`$, probability cutoff $\eta=1/r$ and Gaussian parameter $q'=r^3$. Here $`n_0\le N`$ by (4). The three conditions (7) in that proof hold since $\lambda\asymp s=e^{-r}$, $`q'm/(\eta^2 n_0)\le1/r`$ and $\eta^2/(\lambda r)\to\infty$. The conditional estimates apply to every target in the indicated translate, hence to our representatives. They produce a random reading $`Y_0\in lB_N`$ with

~~~math
 \begin{aligned}
       \mathsf H(Y_0\mid U_0)&\ge\tfrac12\ln\det(2\pi\mathrm e\Sigma)-O_l(W/r),
       \\ \mathsf h(U_0-Y_0)&\le\tfrac12\ln\det(2\pi\mathrm e\Sigma)+O_l(W/r),
 \end{aligned}
~~~

where $\mathsf H$ denotes discrete entropy, $v'=\eta(1-\eta)$ and $\Sigma$ is $lv'$ times the Gram matrix of the last block of columns (the sum of their outer products).

The distinction is that $`\ln(n_0/D)`$ need not be $O(r)$. We keep the absolute error in the atom comparison. The initial dual estimate and all one-dimensional comparisons contribute at most

~~~math
            O_l(m e^{-c r^2}+n_0 e^{-c/(r^2\lambda)})=o(W/r)
~~~

for some $c>0$, because $`n_0/W\ll r^7 s^{-3/2}`$. These logarithmic errors enter additively, once per conditional distribution, in [tilting and averaging](near-full-volume-for-binary-readings-of-a-stable-recurrence.md#entropy-with-most-probabilities-at-the-two-extremes). All determinant normalization, leverage and prefix rounding errors there and in the final block proof are $`O_l(D\eta)=O_l(W/r)`$. In detail the tilt costs $O(D\lambda/(v')^2+D\sqrt\lambda/(\eta(v')^3))$, and the bias of the rounded prefix in whitened coordinates is $`O(\sqrt\lambda\,\eta^{-5/2})`$ per coordinate. Thus the second moment of the error in $\Sigma^{-1/2}$ coordinates is at most $`D+O_l(D\eta)`$, giving the differential entropy bound.

Independently sample $`L_R`$ uniformly in the lattice box $[-R,R]^h$ in basis coordinates of $\Lambda$. The translates of the target are disjoint, so

~~~math
  \mathsf h(U_0+L_R)=\mathsf h(U_0)+\mathsf H(L_R),\qquad
  \mathsf H(Y_0+L_R\mid U_0+L_R)=\mathsf H(Y_0\mid U_0).
~~~

The difference remains unchanged. Mutual information and the two entropy estimates therefore give

~~~math
            \mathsf H(Y_0+L_R)\ge\mathsf H(L_R)+\ln V((1-2\eta)lZ)-O_l(W/r).
~~~

Conditioned on $`\pi Y_0`$, the output $`Y_0+L_R`$ belongs to a translate of the same box enlarged by a bounded amount in each direction for fixed $N,l,\Lambda$, because $`Y_0`$ has finite support. Its conditional entropy is at most $`\mathsf H(L_R)+o(1)`$ as $R\to\infty$ with all other parameters fixed. Hence $`\ln|\pi(lB_N)|\ge \ln V((1-2\eta)lZ)-O_l(W/r)`$. Apply (8) to prove (7).

For the reduction to $P$ the lattice rank is $ua=O(W/r)$ by (6). Thus (7) and (8) give

~~~math
             \ln\frac{|\pi(l B_N)|}{|\pi(B_N)|}
                               =d\ln l+O_l(W/r).
~~~

At $N=n$ the same norm comparison transfers these counts to the original input for each fixed $l$, in particular $l=2$. This proves (1).

## Summing over the retained indices

Return to integer $j$. Assume $`s_j\to0`$ over all indices, with no restriction on its speed. The retained set $\mathcal R$ is infinite by the [record argument](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). At each retained $j$ choose an exact minimizer and write $`K_j^*`$ for its log doubling. Set

~~~math
      Q_j=2\ln|A|-\ln|A+x^n A|,\qquad
      q_j=\frac{Q_j}{n s_j},\qquad
      k_j=\frac{K_j^*\ln(1/s_j)}{n s_j^{4/3}}.
~~~

Here $x^n A$ denotes a scalar multiple. Fix a large retained $J$. For $`0<p\le4/3`$ put $`w_J=1`$. For each later retained $j$ with preceding retained index $i$ put

~~~math
          w_j=1\quad(j=i+1),\qquad
          w_j=\frac{j}{p}\big((s_i/s_j)^p-1\big)\quad(j>i+1).
~~~

Uniformly in this range of $p$,

~~~math
       \boxed{\displaystyle
       \sum_{j\in\mathcal R,\ j\ge J}w_j s_j^p k_j
           \ll \sum_{j\in\mathcal R,\ j\ge J}w_j s_j^p q_j
           \asymp \frac{s_J^p}{p}.}                                 \tag{9}
~~~

The first comparison also holds with the minimum log doubling among the near-minimizers on the left. For example at $p=1/3$, since $`w_j\ge1`$ and $`s_j`$ decreases on the retained indices as proved below, the sum of $`K_j^*/(n s_j)`$ over these indices is $`O(s_J^{1/3}/\ln(1/s_J))`$.

If $`s_j=O((\ln j/j)^3)`$ on the retained indices, the first comparison in (9) is **two-sided** as well for exact minimizers.

We prove (9) for exact minimizers. If $`i<j`$ are consecutive retained indices, $`R_j\le R_{i+1}`$ for $`R_l=l^3s_l`$. Indeed start at $i+1$ and while below $j$ move from each unretained $l$ to a strictly smaller value of $R$ in $(l,2l]$. On overshooting $j$, the landing index is at most $2j$, so retention at $j$ finishes the comparison. In particular $`s_j\le s_{i+1}`$ and $`R_{j-1}>R_j`$ if $j>i+1$, by the same argument starting at $j-1$.

Denote the excess in (1) at index $j$ by $`X_j`$. We have

~~~math
     (s_{j-1}-s_j)_+\ll X_j/n,\qquad
      k_j\ll q_j\asymp X_j/(n s_j)
        \ll\min\left\{\frac1j,\frac{s_j-s_{j+1}}{s_j}\right\}.         \tag{10}
~~~

Indeed $d\ln n=o(n)$ permits prime realization at $n/2$ and $2n$, and the norm bound also transfers the length $2n$ count to the original prime. Apply the [preservation inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) with the two successive lengths $n/2,n$ to get $`n(s_{j-1}-s_j)\le X_j+O(d)`$. With lengths $n,2n$ it gives $`Q_j\le X_j+O(d)`$, while the two-block estimate gives the reverse bound up to constants. Since $`s_{j+1}\le (2S-Q_j)/(2n)`$, (10) follows from (1). This proves the claimed monotonicity on $\mathcal R$.

For $j>i+1$ the strict inequality $`R_{j-1}>R_j`$ in (10) forces $`q_j\asymp1/j`$. Thus $`w_j s_j^p q_j\asymp (s_i^p-s_j^p)/p`$. Moreover $`s_i/s_j\ge(j/(i+1))^3`$, so $`w_j\ge1`$. For $j=i+1$, (10) implies $`s_i/s_j\le1+O(1/j)`$ and therefore $`(s_i^p-s_j^p)/p\ll s_j^p q_j`$. The corresponding upper estimate uses the **next** retained index $l>j$, since $`q_j\ll(s_j-s_l)/s_j`$ gives $`s_j^p q_j\ll(s_j^p-s_l^p)/p`$ uniformly for $`0<p\le4/3`$. The same upper estimate applies at $J$. Summing gives (9).

Finally $`K_j^*\ge d\ln2/4`$. Indeed at $\beta$ the sum of $m$ scalar dilates of the support by $2^l$ for $`0\le l<m`$ has size at least $2^{md}$ by the first $d$ independent positions. Its log size is at most $`S+4m K_j^*`$ by [the additive estimate](a-dyadic-summability-test-using-five-and-ten-copies.md#what-a-small-score-forces). Let $m\to\infty$. Packing gives $`X_j\ll d\ln n\ll j K_j^*`$. When $`s_j=O((\ln j/j)^3)`$, (4) of the [minimum bound](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum) gives $`\ln(1/s_j)/s_j^{1/3}\asymp j`$, hence $`q_j\ll k_j`$ as required.

At arbitrary decay speed the packing comparison gives the necessary lower bound

~~~math
      \sum_{j\in\mathcal R,\ j\ge J} w_j s_j^p
                 \frac{j K_j^*}{n s_j}\gg \frac{s_J^p}{p}.
~~~

Thus under failure the lower limit of $p$ times this last sum as $p\downarrow0$ is positive. We do not have a bound ruling this out.
