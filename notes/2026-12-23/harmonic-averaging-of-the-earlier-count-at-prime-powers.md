# Harmonic averaging of the earlier count at prime powers

## Prime strides on the same words

Use the [overlap construction](the-overlap-and-every-other-block-in-one-prime-cycle.md#selecting-a-degree-and-a-length) under failure of uniform exponential growth. When choosing the unit attaining $H=h(L)$, take one of **least** degree $d$. Use the resulting primes and multipliers $x$, the block length $m$ and $E=mH$. Write

~~~math
           S_r(v)=\ln\left|\sum_{i=0}^{v-1}\{0,x^{ri}\}\right|.
~~~

Thus $r$ is the exponent of the multiplier. We consider prime $r$. Fix $`0<\lambda\le1<C`$ and a finite set $\mathcal R$ of primes at least $`Q=4096\lambda^{-3}`$. The set can be as long as desired and is fixed before taking limits. Put $n=\lfloor\lambda m\rfloor$.

**Theorem.** There is a subset $\mathcal B\subseteq\mathcal R$, possibly depending on the record, and there are $`b_r\ge0`$ such that

~~~math
 \boxed{\begin{aligned}
      \lambda\sum_{r\in\mathcal B}\frac1r
          &\le 1+o(1),\qquad \sum_{r\in\mathcal R} b_r\le1+o(1),
      \\ S_r(v)&=rvH+(1-b_r)E+o(E)
              \qquad(r\notin\mathcal B,\quad n\le v\le Cm).
 \end{aligned}}                                                       \tag{1}
~~~

The second line concerns primes in the chosen list. At the initial width, including the exceptional primes,

~~~math
 \boxed{\displaystyle
      \sum_{r\in\mathcal R}\frac{S_1(rn)-S_r(n)}{rE}
         +\lambda\sum_{r\in\mathcal B}\frac1r
                       \le 1+\frac1Q+o(1).}                           \tag{2}
~~~

All summands are nonnegative. The same choices work on all the prime cycles from a single record. In particular the divergence of the reciprocals of primes allows a sequence of primes $r\to\infty$ and records with

~~~math
       S_r(v)=rvH+E+o(E)=S_1(rv)+o(E)
~~~

uniformly on every fixed compact interval of $v/m>0$. For this diagonal assertion choose successively $\lambda=1/j$, $C=j$, avoiding primes with $`b_r>1/j`$ and the exceptional set by taking a sufficiently long finite list. Then take the record sufficiently late, also ensuring that all positions used fit in its prime cycle.

The scale in (1) counts the number of **selected** positions. At $v=\lfloor\lambda m/r\rfloor$ a separate argument would be needed to control the [shorter ordinary profile](the-piecewise-linear-profile-before-the-block-length.md#possible-limits-for-the-shorter-words).

## The lattice cost and its divisors

Work first at the selected unit $\alpha$ with minimal polynomial $P$. It realizes a strict degree record. Every positive power $`\alpha^r`$ has degree $d$, since otherwise the relative norm to its field would be a nontorsion unit of smaller degree and log measure at most $H$. Indeed the norm is a power of $\alpha$ times a root of unity and grouping the embeddings cannot increase log measure. Write $`P_r`$ for its minimal polynomial. Thus $`H_{P_r}=rH`$, with $`H_F=\ln M(F)`$ throughout. Write

~~~math
             H'=h(\lfloor d(\ln d)^5\rfloor)\sim H .
~~~

This follows from [the height selection (4)](the-overlap-and-every-other-block-in-one-prime-cycle.md#selecting-a-degree-and-a-length) since $d\le L$. Also $`m=O(d\ln d/H)=O(d(\ln d)^4)`$, by the embedding bound $`S_1(v)\le vH+d\ln(6v)`$ at the first crossing, the degree bound there and the subsequent displacement in (6) there. In particular every degree $O(m)$ has minimum positive log measure at least $H'$ eventually. We have $d=o(E)$ and $E\to\infty$.

Let $`f_F(k)`$ be the log covolume of the first $k$ shifts of $F$ and write

~~~math
                      E_F=f_F(m)-mH_F .
~~~

For fixed $r$ and $n\le v\le Cm$, take the greatest-rank minimizing lattice among integer multiples of $`P_r`$ fitting in $v$ positions, at the cost log covolume plus $u=\ln\sqrt2$ times codimension. Denote its codimension by $k$ and its primitive polynomial gcd by $`G=G_r(v)`$, with positive leading coefficient. Then

~~~math
 \begin{gathered}
            \deg G\le k=o(E),\qquad P_r\mid G,\qquad H_G=O(H),
       \\ S_r(v)=v H_G+E_G+o(E),\qquad
       S_r(v)\le v H_F+E_F+o(E)\quad(P_r\mid F,\ \deg F=o(E)).
 \end{gathered}                                                         \tag{3}
~~~

In the upper bound take monic integral $F$ of unit constant term, $`H_F=O(H)`$. Constants in order estimates here may depend on the fixed parameters. The polynomials $G$ are also monic with unit constant term.

Indeed $`S_r(v)\le S_1(rv)=O(E)`$ by monotonicity and the [longer word estimate (9)](the-overlap-and-every-other-block-in-one-prime-cycle.md#lengths-from-one-block-to-any-fixed-multiple). The fair collision log rate $t$ is $O(H)$, and the least log measure along the power line in the marked field is $H$, since it contains $\alpha$. As in the [shorter word estimate (3)](the-piecewise-linear-profile-before-the-block-length.md#nested-polynomials-at-shorter-lengths), the [power comparison (2), (9), (10)](../2026-12-22/a-power-comparison-of-ordinary-and-collision-counts.md) gives $k=o(E)$ and the minimum cost $`B=S_r(v)+o(E)`$. The rank is positive, so $\deg G\le k$. Jensen on the orthogonalized rows in echelon order gives $`(v-k)H_G\le B`$. Both endpoints of $G$ are nonzero, since the minimizer contains a nonzero row with nonzero constant term. Indeed if all constant terms vanish, shift the lattice left by one site. This gives another minimizer and hence the same lattice by uniqueness, impossible in a nonzero finite span. The endpoint magnitudes are at most $`\exp(H_G)<2`$.

The [return to the full shift lattice](the-lattice-cost-above-the-fitted-measure.md#returning-to-the-full-shift-lattice) gives $`f_G(v+j-\deg G)\le B+O(k)`$ for some $0\le j\le k$. Concavity from zero gives $`f_G(v)\le B+o(E)`$. Conversely $`B\le f_F(v-\deg F)+u\deg F`$ by the full trial, including $F=G$. At any fixed comparable widths the [angular comparison (5)](the-width-of-every-threshold-for-binary-and-determinant-counts.md#from-a-determinant-minimizer-to-binary-counts) changes an excess $O(E)$ by $o(E)$ since the degrees are $o(E)$ and the width-to-degree ratios tend to infinity. This proves (3), with the upper bound immediate if $`E_F/E`$ diverges. All such estimates are uniform on the stated width range by applying the arguments to arbitrary sequences of widths.

If $`P_r\mid F\mid G`$ and passage to $F$ removes any nontorsion factor, including one copy of a repeated factor, (3) yields

~~~math
                     E_F\ge E_G+\lambda E-o(E) .                       \tag{4}
~~~

Here $`v(H_G-H_F)\ge n H'`$. On the other hand the [cyclotomic removal lemma (1)](../2026-12-21/removing-the-cyclotomic-part-in-the-presence-of-several-small-factors.md#a-divisor-that-keeps-the-prescribed-power) provides a divisor retaining $`P_r`$ with no cyclotomic factors and excess at most $`E_G+o(E)`$. Its hypotheses are $H'\sim H$, $`m=O(d(\ln d)^4)`$, $d=o(E)$ and the first line of (3) with $`E_G=O(E)`$. Thus by (4) this divisor is exactly the entire nontorsion part $D$ of $G$, and

~~~math
                      E_D=E_G+o(E).                                  \tag{5}
~~~

## Angular vectors and loss under powering

Use the real inner product and optimizing densities $`v_F`$ at width $m$ of the [scalar product estimates (2)–(3)](../2026-12-21/removing-the-cyclotomic-part-in-the-presence-of-several-small-factors.md#the-circle-estimates-and-the-order-of-limits). Constants in these densities are ignored. We recall the rules for fixed finite lists of polynomials of degree $o(E)$, bounded log measure and excess $O(E)$,

~~~math
 \begin{aligned}
       \|v_F\|^2 &= 2E_F+o(E),
          & v_{FA}&=v_F+v_A+o(\sqrt E),
       \\ v_{F^{[q]}}&=\pi_q v_F+o(\sqrt E),
          & v_{F(T^q)}&=\pi_q^*v_F+o(\sqrt E).
 \end{aligned}                                                        \tag{6}
~~~

Here $`F^{[q]}`$ raises the roots to power $q$, summing multiplicities, and $`\pi_q`$ pushes forward by multiplication by $q$ on the circle. The adjoint is for the inner product with weights $1/j$ on positive Fourier indices $j$. Thus $`\pi_q\pi_q^*=qI`$. Coprime monic integral polynomials satisfy $`\langle v_F,v_A\rangle\le o(E)`$. The signed combination estimate in that reference gives excess $O(E)$ for any polynomial formed as a product or exact quotient of a bounded number of entries. For fixed $q$, substitution costs at most a factor $q$ in excess by splitting shifts modulo $q$.

For $r=1,v=m$ the gcd has no nontorsion part beyond $P$, by the strict height bound in the [proof of (8)](the-overlap-and-every-other-block-in-one-prime-cycle.md#why-an-evaluation-almost-separates-the-whole-binary-block). Thus (3) and (5) give $`E_P=E+o(E)`$. We may now use the [rotation calculation (10)–(11)](../2026-12-21/a-single-square-root-for-all-coprime-strides.md#grouping-the-losses-by-the-exact-order-of-a-rotation). For $r\in\mathcal R$ put

~~~math
                    b_r=(1-E_{P_r}/E)_+.
~~~

Then $`E_{P_r}=(1-b_r)E+o(E)`$ and $`\sum b_r\le1+o(1)`$. Indeed the loss $`E_P-E_{P_j}`$ at any fixed $j$ is, up to $o(E)$, the sum over $a\mid j$, $a>1$, of minus half the pairing of $P$ with the product of its rotations of exact order $a$. Each such product is integral and coprime to $P$ by the powered degree property. Use (6) and take $j$ equal to the product of the primes in the list. Its nonnegative excess bounds the sum of the prime losses. All powered excesses in this calculation are $O(E)$ by the [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials), since each power map is injective on the roots.

At $v=n$ write $`G=G_r(n)`$, $`D=D_r`$ for its nontorsion part and

~~~math
                    C_r=D_r/P_r,\qquad a_r=\lambda H_{C_r}/H .
~~~

From (3) using $`F=P_r`$ and from (5) we have

~~~math
          E_{D_r}+a_r E\le E_{P_r}+o(E)\le E+o(E),
              \qquad H_{C_r}\le 2H/\lambda .                          \tag{7}
~~~

In particular $`C_r`$ cannot contain $`P_r`$. Set $`\mathcal B=\{r\in\mathcal R:C_r\ne1\}`$. When $`C_r=1`$, the gcd at every $v\ge n$ in our range also has nontorsion part exactly $`P_r`$. Indeed the old minimizing lattice embeds by zero padding into the later one by [nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), so every later gcd divides the old one. This proves the count in (1) by (3) and (5).

## Removing large substitutions

We show that for every $r,q\in\mathcal R$ with $q\ne r$, no irreducible factor of $`C_r`$ has the form $`R_0(T^q)`$. Fix such $r,q$. Write $`D=D_r=UV`$, where $`U=U_0(T^q)`$ consists of all such factors with multiplicities, and $V$ contains $`P_r`$.

For an irreducible factor $R$ of $V$ other than $`P_r`$, let $\beta$ be one of its roots and let $`e=[\mathbb Q(\beta):\mathbb Q(\beta^q)]`$. This is the common fiber size on its conjugates under powering by $q$. The case $e=q$ would be a full substitution, so $`e<q`$. We use the [relative norm argument](../2026-12-21/removing-the-cyclotomic-part-in-the-presence-of-several-small-factors.md#the-layers-outside-a-full-substitution). For the relative norm $z$ we have $`z^q=(\beta^q)^e`$. Choose integers $a,b$ with $ae+bq=1$. The unit $`z^a(\beta^q)^b`$ has $`q`$th power $`\beta^q`$ and generates its field. It has the same absolute logarithmic height as $\beta$ and degree $\deg R/e$, so its log measure is $`H_R/e`$. Therefore $`e\le H_R/H'`$. For $`P_r`$ the fiber size is one.

Put $s=\lceil4/\lambda\rceil$. Summing the bounds and using (7) shows that every fiber on $V$ has at most $s$ roots, even counting multiplicity. The powered images of $U$ and $V$ are disjoint since $U$ takes entire fibers. Let $`J_i`$, $1\le i\le q$, denote the polynomials with multiplicity at $y$ equal to the $`i`$th largest multiplicity in $D$ among the $q$ preimages of $y$. Then

~~~math
         J_i=U_0\quad(i>s),\qquad
         V^{[q]}=\frac{J_1\cdots J_s}{U_0^s},\qquad
         \sum_{i=1}^q E_{J_i}\le E_D+o(E).                            \tag{8}
~~~

The last assertion is [the powered layer estimate (4)](../2026-12-21/removing-the-cyclotomic-part-in-the-presence-of-several-small-factors.md#the-layers-outside-a-full-substitution), using interleaving at block width $2m$ and comparison from $m$ to $2qm$. The degree times measure error is $o(E)$ for fixed $q,r$.

In particular $`E_{U_0}\le E_D/(q-s)+o(E)`$. Equations (6) and (8) give

~~~math
   \|v_{V^{[q]}}\|
        \le \sqrt{2sE_D}+s\sqrt{2E_D/(q-s)}+o(\sqrt E)
~~~

by Cauchy–Schwarz on the first $s$ layers. Also $`E_U\le q E_{U_0}+o(E)=O(E)`$ by splitting the shifts, so $`E_V=O(E)`$ by exact division. Moving the adjoint in (6), we obtain

~~~math
  \begin{aligned}
     |\langle v_V,v_U\rangle|
        &\le |\langle v_{V^{[q]}},v_{U_0}\rangle|+o(E)
        \\ &\le 2E_D\left(\sqrt{\frac{s}{q-s}}+\frac{s}{q-s}\right)+o(E)
            \le \lambda E/2+o(E).
  \end{aligned}
~~~

Here $s\le5/\lambda$, $`q\ge4096\lambda^{-3}`$, and we used (7). Since $`E_D=E_U+E_V+\langle v_V,v_U\rangle+o(E)`$, this gives $`E_V\le E_G+\lambda E/2+o(E)`$ by (5). If $U$ were nonconstant this would contradict (4). This proves the exclusion.

## Coprime pullbacks and the reciprocal weights

For distinct $r,q\in\mathcal R$ the polynomials $`C_r(T^r)`$ and $`C_q(T^q)`$ are coprime. Otherwise let $\beta$ be a common root, with $`\beta^r`$ a root of an irreducible $`R\mid C_r`$ and $`\beta^q`$ a root of an irreducible $`A\mid C_q`$. If $`[\mathbb Q(\beta):\mathbb Q(\beta^r)]<r`$, the same relative norm argument gives an $`r`$th root of $`\beta^r`$ in its field with log measure $`H_R/r\le 2H/(r\lambda)<H'`$, impossible. Thus the degree ratio is $r$, and likewise the other ratio is $q$. The minimal polynomial of $\beta$ is both $`R(T^r)`$ and $`A(T^q)`$. Since $r,q$ are coprime, all exponents in $R$ are divisible by $q$, contradicting the exclusion.

Set $`w_r=v_{C_r(T^r)}`$. The signed combination estimate and (6) apply by (7). We have

~~~math
 \begin{aligned}
        \langle w_r,w_q\rangle&\le o(E)\quad(r\ne q),
        \\ \|w_r\|^2&=2rE_{C_r}+o(E),
        \\ \langle v_P,w_r\rangle
             &=\langle v_{P_r},v_{C_r}\rangle+o(E)
               =E_{D_r}-E_{P_r}-E_{C_r}+o(E).
 \end{aligned}
~~~

Taking the squared norm with reciprocal weights cancels the entire contribution from $`E_{C_r}`$,

~~~math
       0\le\left\|v_P+\sum_{r\in\mathcal R}\frac{w_r}{r}\right\|^2
          \le 2E-2\sum_{r\in\mathcal R}\frac{E_{P_r}-E_{D_r}}r+o(E).
                                                                         \tag{9}
~~~

For $r\in\mathcal B$ we have $`a_r\ge\lambda H'/H=\lambda-o(1)`$. Thus (7) gives the first bound of (1). Finally $rn\ge m$ eventually for each $r\in\mathcal R$, so (3), (5) and the longer word estimate give

~~~math
          \frac{S_1(rn)-S_r(n)}E
             = b_r+\frac{E_{P_r}-E_{D_r}}{E}-a_r+o(1).
~~~

Use (9) and $`\sum b_r/r\le(1+o(1))/Q`$ to obtain (2).

The [transfer to the prime cycle](the-overlap-and-every-other-block-in-one-prime-cycle.md#transfer-to-the-prime-cycle) preserves all these counts, since for each fixed finite list every position used lies in the first $m\lceil\ln m\rceil$ positions eventually. The argument takes no uniform limit over growing lists before that transfer.
