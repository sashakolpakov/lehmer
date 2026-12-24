# Keeping the two-block loss on a linear number of binary sites

## A mask of optimal order at the original prime

Take the [selected dyadic indices (1)–(3)](../2026-12-19/selecting-an-irreducible-polynomial-at-the-original-prime-width.md) under failure of uniform growth, and **any** minimizing input there. Thus $n=2^j$, the prime has $n$ bits and the order of $x$ is at least $n$. For a mask $I\subseteq[0,n)$ of integer sites put

~~~math
 A_I=\left\{\sum_{i\in E}x^i:E\subseteq I\right\},\qquad
 A=A_{[0,n)},\qquad S=\ln|A|,\quad s=S/n,\quad L=\ln(1/s),
 \qquad Q=2S-\ln|A+x^n A|.
~~~

**Theorem.** There are absolute constants $C,\delta>0$ and a mask $I$ with

~~~math
 \boxed{\begin{aligned}
       |I|&\le C S,
       \\ S-\ln|A_I|&\le C s^\delta Q,
       \\ \left|2\ln|A_I|-\ln|A_I+x^n A_I|-Q\right|&\le C s^\delta Q .
 \end{aligned}}                                                       \tag{1}
~~~

In particular the mask may be chosen by maximizing the ordinary count subject to the size bound. Even on **one cardinality layer** $`A_{I,r}`$, obtained by requiring $`|E|=r`$, there is a set $B$ with

~~~math
    \ln|B|\ge(1-Cs^\delta)Q,\qquad
    B-B\subseteq(A_{I,r}-A_{I,r})\cap x^n(A_{I,r}-A_{I,r}).           \tag{2}
~~~

The lower bound $`|I|\ge (1-o(1))S/\ln 2`$ follows immediately from (1). The [previous size bound](../2026-12-23/the-size-of-a-sparse-subset-in-terms-of-the-two-block-loss.md) contains an additional term of order $s^{-\epsilon}\sqrt{nQ/L}$, which need not be $O(S)$ from the available bounds on $Q$. We use three intermediate widths and prove a degree saving at all three, even though the multiplier need only minimize at the final width.

## The scales

By selection, the ordinary algebraic lift $\alpha$ is a minimizing nontorsion unit at width $n$. Its minimal polynomial $P$ has degree $d$ and log Mahler measure $H$. We have $s\to0$ and

~~~math
  \frac{S}{j(\ln j)^2}\ll Q\ll\frac Sj,\qquad
  j\gg s^{-1/3}\ln j,\qquad H\sim s,\qquad
  d\ln n=o(S).                                                       \tag{3}
~~~

All binary equalities through $2n$ agree with the prime reading. If $j>s^{-2}$, the cited previous bound, with $\epsilon=1/100$, gives the first two claims of (1), since the excess there is $O(Q)$. For the construction below assume $j\le s^{-2}$. In particular

~~~math
                n/Q\ll s^{-4},\qquad L\asymp\ln j .
~~~

Use the greatest-rank minimizing lattice $`M_w`$ for

~~~math
  C(w)=\min_{M\subseteq\Lambda_P(w)}
             \{\ln\det M+u(w-\mathop{\mathrm{rank}}M)\},\qquad
             u=\ln\sqrt 2 ,
~~~

where $`\Lambda_P(w)`$ is the integer lattice of multiples of $P$ fitting in $w$ positions. Determinants are Euclidean covolumes. These lattices are saturated and include all translates of the shorter optimizers that fit. The [native estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and [monotonicity after subtracting the linear term](../2026-12-23/a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale) give

~~~math
                         C(w)\le ws+O(Q)\quad(w\le n).
~~~

The full gcd at $n$ has log measure $H$ by the selection theorem.

Take $a=0.64,0.82,1$ successively and put $t=s^a$. In each interval $[Q/t,2Q/t]$ we can choose $w$ where the codimensions at $w,w+1$ coincide. Indeed the cost throughout is $O(Q)$, the lattices are nonzero and the codimensions are nonincreasing by the two shift inclusions. By the [consecutive width argument](../2026-12-23/a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-polynomial-multiple-at-the-full-width), $`M_w`$ consists of all fitting shifts and combinations of a monic unit polynomial $G$, of degree $D$ equal to that codimension. We have $P\mid G$. Denote these three widths and polynomials by $`w_i,G_i`$ in increasing order of $a$. Set $`w_4=n`$.

Write $`H_F=\ln M(F)`$ for a log measure, $`f_F(v)`$ for the log volume of the first $v$ coefficient shifts and $`E_F(v)=f_F(v)-vH_F`$. Then

~~~math
     D L\ll Q,\qquad f_G(w)\ll Q,\qquad H_G\ll t,\qquad
     E_G(w)\le E_F(w)+O(tD)\quad(P\mid F\mid G).                      \tag{4}
~~~

Indeed $D\le C(w)/u\ll Q$ and the [disjoint block bound](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives $`f_G(w-D)\ge(D/2)\ln\lfloor w/D\rfloor`$. The increments of $`f_G`$ are nonincreasing by translation and at least $`H_G`$ by Jensen, so $`f_G(w)-f_G(w-D)\ll tD`$. Testing the shifts of $F$ at $w$ gives $`f_G(w-D)+uD\le f_F(w-\deg F)+u\deg F`$. Subtract $`wH_G`$ and use $`H_G\ge H_F`$.

## Powers at the marked root

We prove a stronger bound for each of the three polynomials,

~~~math
                          D L\ll s^\eta Q                             \tag{5}
~~~

for an absolute $\eta>0$. Put $K=\mathbb Q(\alpha)$. There is no nontorsion algebraic unit of degree at most $d$ and log measure at most $H/2$. Indeed its log binary count is at most $`nH/2+d\ln(2n)<S`$ by [embedding and packing](../2026-12-19/a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) and (3).

For every prime $q$ in the range $R\le q\le4R$, $R=t^{-1/3}$, we have $\mathbb Q(\alpha^q)=K$. To see this, write $e=[K:\mathbb Q(\alpha^q)]$. If $`1<e<q`$, taking norms shows that $(\alpha^q)^e$ is a $`q`$th power in the smaller field. Bézout then makes $\alpha^q$ a $`q`$th power there. Its chosen $`q`$th root in that field is an algebraic unit of degree at most $d/e$, with the same absolute logarithmic height as $\alpha$ and hence log measure at most $H/e$, impossible.

If $e=q$, the minimal polynomial is $`P(T)=P_0(T^q)`$ for the minimal polynomial of $\alpha^q$. Binary counts then multiply exactly on splitting the powers into congruence classes modulo $q$. Each class is an ordinary word at $\alpha^q$ of length $\lfloor n/q\rfloor$ or $\lceil n/q\rceil$. The shorter length already admits a collision, since its log count is at most $`S/q<\lfloor n/q\rfloor\ln 2`$. Concatenating these $q$ lists at $\alpha^q$ gives a **strictly** smaller count than their product. Indeed translate a nonzero binary difference relation of the shorter length to straddle the first junction, with its first nonzero coefficient immediately before that junction. Both partial readings differ, since the first difference is a single nonzero term. This contradicts minimality at $n$.

Also $\alpha$ is not an $`r`$th power in $K$ for any prime $r$, by the same exclusion of a smaller log measure. Write $`\zeta_q`$ for a primitive $`q`$th root of unity. The [abelian subfield estimate (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) gives

~~~math
         [K\cap\mathbb Q^{\rm ab}:\mathbb Q]\ll (\ln(2d))^3
                                                 \ll s^{-6}.
~~~

Thus we may discard $O(L)$ primes and have $`[K(\zeta_q):K]=q-1`$ for every remaining prime. Indeed the intersections $`K\cap\mathbb Q(\zeta_q)`$ have degrees multiplying in their compositum by disjointness of the distinct prime cyclotomic fields.

Suppose $\beta$ is a root of $G$ with $\beta^r=\alpha^q$ for two remaining primes, allowing equality. Except for $(r,\beta)=(q,\alpha)$, its irreducible factor costs at least $(q-1)H$ in log measure.

* If $r=q$, then $`\beta=\alpha\zeta_q^b`$ with $q\nmid b$. We have $`\mathbb Q(\beta)=K(\zeta_q)`$ because $\beta^q$ generates $K$. This factor has degree $d(q-1)$.
* If $r\ne q$, then $K\subseteq\mathbb Q(\beta)$ and the relative degree is $r$. Otherwise the norm and Bézout argument makes $\alpha^q$ an $`r`$th power in $K$ and then so is $\alpha$. The degree $rd$ and absolute height ratio $q/r$ give log measure $qH$.

One irreducible factor can affect at most one $q$. In the second case the ratio of the absolute heights determines $q/r$ in lowest terms. The first case has ratio one and its degree determines $q$. By (4) the number of affected primes is at most

~~~math
       O(t/(Rs))=o(R/\ln R),\qquad
       \frac{t}{R^2s}=s^{5a/3-1}\le s^{1/15}.
~~~

Discard them. We retain $m\asymp R/\ln R$ primes, and in the combined list of powered roots the marked image $\alpha^q$ arises only from $\alpha$ at stride $q$. Repeated roots count as one entry with their full multiplicity.

## Degree saving by sorting the remaining powers

We use [forward decay (1)–(3)](../2026-12-22/forward-decay-with-unequal-widths.md#a-cut-retaining-the-marked-root) with width $w$, size $wt\asymp Q$, every input equal to $G$, and rank exponents $0.04,0.08$. Here we record the adjustment for strides up to $4t^{-1/3}$ in place of $4t^{-1/4}$.

In the notation of that proof write $`Q_*=4t^{-1/3}`$ for its stride bound, $m$ for its list size and $W=2mw$ for its sorting width. The width comparisons (5) there are unchanged. In (6) we still have $`4Q_*W\le8w/t`$ for small $t$ and $`mQ_*t=O(t^{1/3})`$. Thus the degree errors are absorbed as before. In the interaction estimate after (7) the two costs use $`mQ_*t`$ and $`mQ_*D/w`$, both $O(t^{1/3})$. Replace $\sqrt t$ in the error of (8) there by $t^{1/3}$, keeping the same short width $\lfloor w\sqrt t\rfloor$ in (5). This gives the same (9), since $t^{1/3}\le t^{0.04/2}$. The tail iteration is unchanged.

By (4) and the capped comparison $`E_F(w)\le\mathcal L_F(w)\le E_F(w)+(\deg F)/2`$, the input error in that theorem is $O(D/Q)$. Its marked-image condition holds by the exclusions above. Thus at some rank $t^{-0.04}\le b\le t^{-0.08}$, writing $`V_b`$ for the sorted layer, $`R_q=\gcd(G,V_b(T^q))`$ and $`U_q=G/R_q`$, we have for an absolute $\kappa>0$

~~~math
             L\sum_q\deg R_q\ll\sum_q E_{R_q}(w)
                                          \ll m(D+t^\kappa Q).
~~~

The first inequality is the disjoint block bound on divisors in (5) there. Subtracting the $`b`$th multiplicity with floor zero leaves fewer than $b$ nonconstant sorted layers for the $`U_q`$. Each divides the lcm of the first powered layers of $G$ at the chosen primes. The [successive resultant bound (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) at $w$ gives lcm degree $O(\sqrt m Q/L)$, since $`f_G(w)\ll Q`$ and $w/R\gg Q t^{-2/3}$. Sorting preserves total degree. Hence

~~~math
              L\sum_q\deg U_q\ll b\sqrt m Q\ll t^{0.07}mQ .
~~~

Add, divide by $m$ and absorb the $O(D)$ term into $DL$ to obtain (5).

## Enlarging one suffix

Take $`w=w_i`$, $`N=w_{i+1}`$, $`G=G_i`$ and retain the notation $D,t$ of this step. Given a binary mask on the last $w$ positions with at least $`K_0`$ readings modulo $G$, we can add $O(Nt)$ sites to the left so that the log number of readings **modulo $`M_N`$** is at least

~~~math
     \boxed{\displaystyle
      \ln K_0+\ln\det M_N-\ln\det M_w-O(D\ln(\mathrm e N/D)+DL).}      \tag{6}
~~~

Here a reading modulo a lattice means the coset of the binary coefficient vector. At intermediate endpoints $`M_N`$ is the full lattice of the next polynomial. At the final endpoint we handle the further quotient below.

Let $`T_l`$ be the lattice of multiples of $G$ fitting at width $l$, $`F_l=\ln\det T_l`$, and $`P_l`$ the orthogonal projection off its real span in $D$ orthonormal coordinates. Then $`T_w=M_w`$ and $`T_N\subseteq M_N`$ by translating all shifts. As in [suffix comparison (7)](../2026-12-22/a-support-lower-bound-at-the-minimum.md#rounding-a-prescribed-center), the final $w$ columns of $`P_N`$ are $`R_0 P_w`$ for an invertible matrix $`R_0`$ with

~~~math
                \ln|\det R_0|=F_w-F_N .
~~~

Write $`f_j`$ for the columns of $`P_N`$ and $`Q_j=\sum_{l\ge j} f_l f_l^\top`$ in the $N$ sites. For $`j<N-w`$,

~~~math
                  f_j^\top Q_{j+1}^{-1}f_j\le C_1t .
~~~

Indeed identify the columns from $j$ onward with an invertible change of the projection at width $N-j$, using the same suffix comparison. Removing the first column then gives $`1+f_j^\top Q_{j+1}^{-1}f_j=\exp(2(F_{N-j}-F_{N-j-1}))`$ by the determinant lemma. These increments are $O(t)$ by (4) and concavity.

Apply the [backwards selection (2)–(3)](../2026-12-23/keeping-the-ordinary-count-on-a-sparse-binary-subset.md#a-backward-selection-preserving-the-future-gram-matrices) with $`p=C_2t<1/2`$ and $`C_1/C_2<67/3200`$. Count the full suffix in the matrices only. Explicitly start with $`R_{N-w}'=Q_{N-w}`$ and scan the prefix backwards. Retain $j$ if

~~~math
           f_j^\top (R_{j+1}'-pQ_{j+1})^{-1}f_j>1,
~~~

where $`R_j'`$ is the sum over retained sites from $j$ onward including the full suffix. The positive difference stays positive. Its log determinant rises by at least $\ln(2-p)$ on a retention and falls by at most $2p$ on a skip. It ends at most zero and starts at $`D\ln(1-p)+2(F_w-F_N)`$. Since $`F_N-F_w\ll Nt`$, at most $O(Nt)$ prefix sites are kept. Also $`R_0'\succeq pI_D`$, and for each retained prefix site $`f_j^\top(R_{j+1}')^{-1}f_j\le C_1/C_2`$.

Use signs on a fixed mask, equivalent to bits for counting lattice readings by saturation. Let $Z$ be the image under $`P_N`$ of the cube $[-1/32,1/32]$ on the retained prefix and the **full** suffix, with other coordinates zero. Its volume is at least $16^{-D} p^{D/2}$ by the zonotope formula, Cauchy–Binet and the bound on $`R_0'`$.

For every $y\in Z$ the [prefix rounding argument before (4)](../2026-12-23/keeping-the-ordinary-count-on-a-sparse-binary-subset.md#rounding-on-the-retained-sites) gives prefix signs whose projection $z$ satisfies

~~~math
                    \|R_0^{-1}(z-y)\|\le51\sqrt D+\sqrt w .
~~~

Indeed each retained column has a representation on later retained columns and the full suffix with squared coefficient norm below $67/3200$. Use those representations in the lower triangular rounding theorem, projecting the suffix rows by $`P_w`$. The inverse error has norm at most $51\sqrt D$ for the prefix center. The suffix part of the center costs at most $\sqrt w$.

Adjoin each of the $`K_0`$ distinct suffix readings on the actual suffix mask. Their projections in $`P_w`$ coordinates have norm at most $\sqrt w$. Thus each $y\in Z$ is within $`R_0(53\sqrt w\,\mathbb B_D)`$ of at least $`K_0`$ distinct outputs in $`P_N`$ coordinates, where $`\mathbb B_D`$ is the unit ball. Integrate over $Z$. Each output covers volume at most $`|\det R_0|(C\sqrt{w/D})^D`$. This proves a log count at least

~~~math
            \ln K_0+F_N-F_w-O(DL+D\ln(\mathrm e w/D))
~~~

before reducing modulo $`M_N`$.

For the reduction, $`\Gamma=P_N M_N`$ has rank $h\le D$ and $`\ln\det\Gamma=\ln\det M_N-F_N`$. Each fiber is bounded by the number of points of $\Gamma$ in a ball of radius $2\sqrt N$ centered at zero, by taking differences. For $h>0$ this number has logarithm at most

~~~math
              -\ln\det\Gamma+O(h\ln(\mathrm e N/h)).
~~~

Indeed $e^u\Gamma^\vee$ is weakly stable by optimality of $`M_N`$, since every orthogonal quotient of $\Gamma$ lifts to one of $`M_N`$. Majorize by a Gaussian of width $2\sqrt{N/h}$ times $e^{h/2}$, apply Poisson summation and the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). For $h=0$ the fiber is a singleton. Subtracting gives (6).

## Starting the induction and returning to the prime

At $`w=w_1`$, denote the log binary count at $\alpha$ by $`S_w`$ and put $`b=S_w/w`$. We have

~~~math
            \ln\det M_w-O(b^{1/20}Q)\le S_w\ll Q,\qquad
                           s/2\le b\ll t .
~~~

For the upper bound, the projection off $`M_w`$ sends $\mathbb Z^w$ to a lattice of determinant $`1/\det M_w`$, with a fundamental cell inside the projected centered unit cube by rounding coordinates before projection. All binary outputs modulo $`M_w`$ therefore number at most $`\det M_w(C\sqrt{w/D})^D`$ by the volume of a ball. This also bounds the count at $\alpha$. The lower estimate follows from the [growing lattice penalty (1)](../2026-12-23/a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-bound-for-one-recurrence), since $`C(w)\le B_{\ln(1/b)/4}(w)`$ and $`0<X_w=S_w-wH_G\le S_w`$. Concatenation gives the lower bound on $b$.

Use the [weighted sparse selection proof (8)](../2026-12-23/keeping-the-ordinary-count-on-a-sparse-binary-subset.md#a-weighted-choice-closer-to-the-square-root) with $\epsilon=1/100$. We spell out the input at this nonminimizing length. Before the final substitution of the minimizing rank estimate, that proof gives a mask of size $O(w b^{1/2-\epsilon})$ with loss in log count at most

~~~math
            O\big(D\ln(1/b)+Y b^{\epsilon/4}\big),
     \qquad Y=C(w)-wH_G .
~~~

Indeed the [initial lattice estimates](../2026-12-23/a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale) give $`1\ll Y\le48 S_w`$ and the shorter length bounds $`B_\lambda(l)\le lH_G+Y`$ for $\lambda\le u$, without minimality. These are the inputs for changing the recurrence at $\lambda=\sqrt b$. The weighted selection and Gaussian strip estimates there give loss $O(Y/B)$ at $B=b^{-\epsilon/4}$ before the final projected volume, where the extra charge is $O(D\ln(1/b))$ as $`M_w`$ has codimension $D$. This is the error displayed at the end of that proof before using the rank hypothesis.

By (5) the loss is $O(s^\delta Q)$ for some $\delta>0$, and the mask size is

~~~math
          O(Q s^{-0.64(1/2+\epsilon)})=O(S)
~~~

by (3). Its readings modulo $`M_w`$ are at least as numerous as at $\alpha$. Hence we can start (6) with $`\ln K_0\ge\ln\det M_w-O(s^\delta Q)`$.

Apply (6) three times, translating each previous mask onto the last $`w_i`$ positions. By (5) and $n/Q\ll s^{-4}$ each error is $O(s^\delta Q)$ after decreasing $\delta$, since $z\ln(\mathrm e n/z)$ increases on $`0<z\le n`$. The extra sites cost

~~~math
                 O(Q s^{-0.18}+Q s^{-0.18}+ns)=O(S).
~~~

The log count modulo $`M_n`$ is now at least $`\ln\det M_n-O(s^\delta Q)`$. Write $k$ for its codimension, at most $`\deg G_3`$ by inclusion of all shifts. As in the ball bound above, the whole width with digits $0,1,2$ modulo $`M_n`$ gives at most

~~~math
                 \det M_n(C\sqrt{n/k})^k
                     \le\det M_n\exp(O(s^\delta Q))
~~~

readings. Any single fiber of the map from full binary readings modulo $`M_n`$ to readings at $\alpha$, translated by one representative for every value at $\alpha$, gives disjoint sets inside those ternary readings. Hence its size is at most the last bound divided by $e^S$. The logarithmic loss after this final reduction leaves at least $S-O(s^\delta Q)$ on the chosen mask, proving the first two claims of (1).

The third follows by the [largest fiber argument (7)](../2026-12-23/keeping-the-ordinary-count-on-a-sparse-binary-subset.md#consequences-for-the-loss), which uses only this deficit and the full alphabet comparison at $n$. For (2), take the most numerous layer of **distinct readings**, losing at most $\ln(n+1)=o(s^\delta Q)$ by (3). The largest fiber of $(u,v)\mapsto u+x^n v$ on its square has at least $\exp(Q-O(s^\delta Q))$ elements. Take $B$ to be the first coordinates, which are distinct within that fiber. Their differences have the two asserted representations.

This controls the number of available positions for a family of carries of nearly full log size. It gives no contradiction yet between their number and the permitted two-block loss.
