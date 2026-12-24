# Simultaneous slopes and an integral test for four reciprocal blocks

## A family with arbitrary middle spacing

Fix an integer $Q\ge2$ and real constants $A,C>0$. Let $p$ be prime, $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$ have order at least $n$. Take any signs $\epsilon,\delta,\tau$, any positive integers

~~~math
                 u\le Cv,\qquad 2v\le w,\qquad w+2u\le An,
~~~

and put $y=\epsilon x^u$, $f=1+Qy$, $g=1+Q/y$. Suppose

~~~math
        \boxed{\displaystyle
           fg(1+\tau x^w)+\delta g x^v+\delta\tau f x^{w-v}=0.}       \tag{1}
~~~

**Theorem.** For some $c=c(A,C,Q)>0$,

~~~math
                 \left|\sum_{j=0}^{n-1}\{0,x^j\}\right|\ge e^{cn}.
~~~

In fact every atom for independent fair bits has probability at most $e^{-cn}$. The blocks may overlap and $w=2v$ is allowed. When the two middle blocks are separate, neither $f$ nor $g$ divides all three blocks opposite an end. We use the product of a quotient with its inverse-argument value to obtain a bounded algebraic number at every conjugate.

### The small power

Otherwise take a sequence on which the negative log largest atom is $o(n)$. Then $n\to\infty$ by conditioning on all but one bit. The [transfer to the full word](../2026-12-18/two-distinct-four-term-relations-force-exponential-binary-growth.md#transfer-to-the-full-prime-field-word) supplies a reciprocal nontorsion algebraic unit $\xi$ reducing to $x$, of degree $d=o(n)$ and log Mahler measure $H=o(1)$. Write $h=H/d$ and let $N$ denote the norm from $\mathbb Q(\xi)$. Relation (1) holds at $\xi$, since after multiplication by $T^u$ its polynomial has bounded coefficient one-norm and degree at most $An$. Any nonzero norm would be divisible by $p$ and have log absolute value at most $`O_Q(d)+AnH=o(n)`$. The polynomial has constant term $\epsilon Q$.

We will use $u h\to0$. At a conjugate of smallest modulus $r$ the gap after the constant term gives $`1\ll_Q r^{\min(u,v)}`$. By [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545) applied to $\xi^{-1}$, $d\ln(1/r)\ge(\ln 2)/4$. Thus $\min(u,v)h\to0$. Hence $u h\to0$ by $u\le Cv$.

### An exceptional conjugate

Use $y=\epsilon\xi^u$ and again write $f=1+Qy$, $g=1+Q/y$. Neither vanishes since $y$ is a unit. The Galois law of $y$ tends to Haar on the circle by [Bilu's theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1). Moreover,

~~~math
                 \frac{\ln|N(f)|}d=\frac{\ln|N(g)|}d=o(1).           \tag{2}
~~~

Indeed (1) implies that $f$ divides $g$ and $g$ divides $f$ in the ring of integers, since $\xi$ is a unit. Their common ideal divides $Q^2-1$ by eliminating $y$. At each prime dividing this fixed integer the common valuation is bounded and its mean tends to zero by the [finite-place estimate (6)](a-polynomial-divisibility-test-for-one-sparse-relation.md#two-distribution-estimates) applied to the primitive polynomial $1+\epsilon QT$ at $\xi^u$. That estimate applies because $u h=o(1)$.

Hereafter use $f(z)=1+\epsilon Q z^u$ and $g(z)=f(1/z)$ at a conjugate $z$. If $`|z|\ge1`$ then $`|f(z)|\ge Q-1`$. If $`|z|\le1`$ then $`|g(z)|\ge Q-1`$ and (1) gives

~~~math
           f(z)(1+\tau z^w+\delta\tau z^{w-v}/g(z))=-\delta z^v,
              \qquad |f(z)|\ge |z|^v/3 .
~~~

Consequently

~~~math
                        \liminf v h\ge\ln Q .                          \tag{3}
~~~

Indeed truncate $`\ln|f(z)|`$ from below at $-\ln 3$. The lower limit of the truncated mean is at least $\ln Q$ by weak convergence and Jensen's formula, since $`|1+Qe^{it}|\ge1`$. The loss on removing the truncation is at most $v h$ by the displayed bounds. Apply (2).

Define the rational functions

~~~math
   \gamma(z)=1+\delta z^v/f(z),\qquad
   \eta(z)=\gamma(z)\gamma(1/z).
~~~

At every conjugate of $\xi$, relation (1) says

~~~math
     \gamma(z)=-\tau z^w\gamma(1/z),\qquad
               \eta(z)=-\tau z^{-w}\gamma(z)^2 .                     \tag{4}
~~~

For $`|z|\ge1`$ this gives $`|\eta(z)|\le4`$ since $w\ge2v$. The same holds at the inverse.

At a conjugate $z$ of maximum modulus, $`|z|^v\to\infty`$ by (3), the house bound and $H\to0$. Thus $\gamma(1/z)\to0$ by (4). This forces $g(z)\to0$, whence $\epsilon z^u\to-Q$ and $f(z)\to1-Q^2$. In particular

~~~math
            \limsup |\eta(z)|\le (Q^2-1)^{-2}\le1/9 .                 \tag{5}
~~~

### The typical conjugates

The remaining ingredient is a bound on the interval seen by almost all embeddings. Replace $z$ by its inverse when $`|z|<1`$, which preserves $\eta$ and $\cos(u\arg z)$. Write

~~~math
 R=|z|^v,\quad a=\delta e^{iv\arg z}/f(z),\quad
                         b=\delta e^{iv\arg z}/\overline{g(z)} .
~~~

Then $R\ge1$, $`|a|\le1`$, and $a-b\to0$ in probability since $`|z|^u\to1`$ in probability. By (4),

~~~math
 R^2|1+b/R|\le|1+Ra|\le R|1+a/R|\le R|1+b/R|+|a-b|.
~~~

The middle inequality follows by squaring. This gives $`(R-1)(R-|b|)\le |a-b|`$, so $R\to1$ in probability. Thus $\eta(z)$ differs from $`|1+a|^2`$ by a quantity tending to zero in probability.

Write $\theta=\arg(\epsilon z^u)$ up to sign in $[0,\pi]$. Its law tends to uniform probability there, and the distance of $\eta(z)$ from the interval

~~~math
   I(\theta)=[(1-s)^2,(1+s)^2],\qquad
                   s=(5+4\cos\theta)^{-1/2}
~~~

tends to zero in probability. Indeed $`|1+Qe^{i\theta}|\ge |1+2e^{i\theta}|`$ for $Q\ge2$.

Take the integer polynomial

~~~math
                     P(T)=(T-1)^2(T-2)(T^2-3T+1).
~~~

All its roots are greater than $1/9$, so (5) gives $P(\eta(\xi))\ne0$ eventually. The denominator of $\eta(\xi)$ divides $fg$. Therefore (2) and the nonzero integer norm after multiplication by $(fg)^5$ give

~~~math
 \begin{aligned}
 0&\le\liminf\frac1d\ln|N(P(\eta(\xi)))|
 \\ &\le\limsup\frac1d\ln|N(P(\eta(\xi)))|
    \le\frac1\pi\int_0^\pi\ln\max_{t\in I(\theta)}|P(t)|\,d\theta .
 \end{aligned}                                                       \tag{6}
~~~

For the last step, the maximum is continuous and bounded away from zero since the interval always contains $[4/9,16/9]$. Use uniform continuity of $P$ on $`|z|\le4`$ and the uniform upper bound on the logarithm there.

The right hand side is strictly negative. Here are rational bounds for checking its sign. Use sixteen equal subintervals and the larger interval $I$ at the right endpoint of each. For the first eight use the eighth bound. The rows below bound $1000s$ and $`100\max|P|`$ from above.

~~~math
 \begin{array}{c|rrrrrrrrr}
 j&8&9&10&11&12&13&14&15&16\\ \hline
 1000s&448&487&538&601&680&774&877&965&1000
 \\ 100\max|P|&19&27&45&72&137&774&2757&6591&9000
 \end{array}
~~~

For $`j<16`$, bound $\cos(j\pi/16)$ below by $`\sum_{k=0}^7(-1)^k(22j/112)^{2k}/(2k)!`$ using $`\pi<22/7`$ and the alternating remainder. For the last row evaluate at the enlarged endpoints and the critical points. Besides $1$ they are the roots of $5T^3-23T^2+31T-11$, one each in the intervals $[557,558]/1000$, $[1648,1649]/1000$ and $[2394,2395]/1000$ by sign changes. Substitution in the factored expression bounds the three absolute values by $0.11,0.19,0.36$ respectively. The third point is outside the enlarged intervals for $j\le10$. The product of the sixteen bounds after dividing by $100$ is less than $0.26$. This contradicts (6), proving the theorem.

## Simultaneous slopes for a general sparse relation

We give a general version of the loss estimate behind (3). This part allows arbitrary spacings, with no fixed ratio between short gaps. It gives necessary conditions on every sequence with subexponential largest-atom decay. It does not require that the number of terms in (1) be retained.

Use the same $p,n,x,A$ and lift $\xi,d,H,h$ as above along such a sequence. Suppose a nonzero integer polynomial of coefficient one-norm at most a fixed $K$ and degree at most $An$ vanishes at $x$. It vanishes at $\xi$ by the same norm argument. Take an inclusion-minimal nonempty vanishing subsum of its terms at $\xi$, and remove the common power of $T$. After passing to a subsequence we can fix all its coefficients and the number of terms.

Multiply the exponents by $h$ and take limits. These limits are finite. Indeed at a cut between consecutive exponents $`a<b`$ the sum up to $a$ is a nonzero algebraic integer. At $`|z|\ge1`$ it has modulus at most $`K|z|^a`$, and at $`|z|\le1`$ at most $`K|z|^b`$ by the other side of the equality. Taking the norm gives

~~~math
                            (b-a)h\le\ln K .                          \tag{7}
~~~

Moreover the largest scaled exponent stays bounded below by a positive constant by [Dobrowolski's sparse-factor lemma](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3), since $e^H-1\sim H$.

Group terms having the same limit. Let $`w_i`$ be the initial exponents of these groups, with

~~~math
            0=t_0\lt t_1<\cdots\lt t_r,\qquad w_i h\to t_i,\quad r\ge1 .
~~~

Use the [independent integer coordinates](a-polynomial-divisibility-test-for-one-sparse-relation.md#from-the-prime-to-independent-integer-coordinates) on all the within-group offsets. Explicitly, pass to a subsequence where every fixed integer relation on the offsets either holds eventually or fails eventually. Divide the free group of integer combinations by the saturated subgroup of eventual relations, and take fixed representatives of a basis. Their values $`c_j`$ satisfy $M h\to0$ where $`M=\max(1,\max_j|c_j|)`$, and every fixed nonzero integer combination of them is eventually nonzero. Thus the equation becomes

~~~math
            \sum_{i=0}^r \xi^{w_i} A_i(Y)=0,\qquad
                           Y=(\xi^{c_1},\ldots,\xi^{c_k})              \tag{8}
~~~

with fixed nonzero integer Laurent polynomials $`A_i`$. Divide out their common Laurent factors over $\mathbb Q$ and take integer coefficients by a common scalar. The removed factors evaluate to nonzero values eventually by the sparse-factor lemma. With no coordinates the factor tests below are empty.

Let $\iota$ invert every variable. Take one primitive integral representative $F$ of each irreducible Laurent factor of the $`A_i`$ and $`A_i^\iota`$, up to associates. Use the multiplicities

~~~math
           a_i=\mathop{\mathrm{ord}}_F A_i,\qquad
           b_i=\mathop{\mathrm{ord}}_F A_i^\iota .
~~~

These depend on $F$. Let $`\mathcal S_F`$ consist of the real numbers $\lambda$ for which **both** minima

~~~math
             \min_i(a_i+\lambda t_i),\qquad
             \min_i(b_i-\lambda t_i)                                  \tag{9}
~~~

are attained at least twice. This set is finite, since the $`t_i`$ are distinct. Let $m(F)$ denote the torus average of $`\ln|F|`$.

**Slope and mass conditions.** There exist nonnegative weights $`L_{F,\lambda}`$ on these finite sets such that

~~~math
 \begin{aligned}
 &\sum_{\lambda\in\mathcal S_F}L_{F,\lambda}\le m(F),
 \\ &\sum_F\sum_{\lambda\in\mathcal S_F}
                 \max(0,\pm\lambda)L_{F,\lambda}\le1
                     \qquad\text{for each sign separately}.
 \end{aligned} \tag{10}
~~~

The first line of (10) is an equality whenever $`a_i`$ or $`b_i`$ has a unique minimum. In that case $`0\notin\mathcal S_F`$, so if $m(F)>0$ at least one simultaneous nonzero slope is mandatory. All factors share the two bounds in the second line.

If $F$ and $F^\iota$ are coprime and every nonzero root of $`F(T^{c_1},\ldots,T^{c_k})`$ is eventually in the closed unit disk, the negative slopes for $F$ can be deleted. If the roots are all outside the open disk, the positive slopes can be deleted. In particular, an empty required set, or a violation of the shared inequalities for every possible limiting decomposition, rules out slow decay.

### Simultaneous small values

We first record the precise consequence of the [small polynomial in a power of an ideal](a-polynomial-divisibility-test-for-one-sparse-relation.md#a-polynomial-small-at-simultaneous-zeros). Write $\ln^- t=\max(0,-\ln t)$, and use uniform averages over the $d$ embeddings at each place. For a primitive irreducible $F$ as above and a fixed nonzero integral Laurent polynomial $B$ coprime to $F$,

~~~math
 \begin{aligned}
 \lim_{b\downarrow0}\limsup\mathbb E_\infty\left[\min(\ln^-|F(Y)|,\ln^-|B(Y)|)\mathbf1_{\{\max(|F(Y)|,|B(Y)|)\lt b\}}\right]&=0,
 \\ \sum_\ell(\ln\ell)\mathbb E_\ell
                       \min(\nu_\ell(F(Y)),\nu_\ell(B(Y)))&=o(1).
 \end{aligned} \tag{11}
~~~

Here $\ell$ runs over rational primes and $`\nu_\ell(\ell)=1`$. In the first line the notation includes the action of each embedding on $Y$.

Indeed, for any sufficiently large fixed integer $j$, take a nonzero integer polynomial $`J_j\in(F,B)^j`$ over the rational Laurent ring with $`\ln\|J_j\|_1=o(j)`$ as $j\to\infty$. Every fixed nonzero Laurent polynomial is eventually nonzero at $Y$ by the sparse-factor lemma. The product formula bounds the sum of the mean negative log at infinity and the mean finite valuations of $`J_j(Y)`$ weighted by $\ln\ell$ by

~~~math
              \mathbb E_\infty\ln^+|J_j(Y)|
                      \le \ln\|J_j\|_1+O_j(Mh).
~~~

At a finite place the valuation of $`J_j(Y)`$ is at least $j$ times the minimum in (11) minus the valuation of a fixed denominator. On taking the nonnegative part the lost amount is at most the smaller of this denominator valuation and $`j\nu_\ell(F(Y))`$. Its average is $o(1)$ by the [fixed-prime estimate](a-polynomial-divisibility-test-for-one-sparse-relation.md#two-distribution-estimates), since only finitely many primes occur for fixed $j$.

At infinity, on $`|F(Y)|,|B(Y)|<b<1`$, the ideal expression gives a lower bound for $`\ln^-|J_j(Y)|`$ of $j$ times the minimum in (11) minus $`O_j(1+M|\ln|z||)`$, with $z$ the image of $\xi$. The mean radial error is $`O_j(Mh)=o(1)`$. For the constant error the limiting upper proportion of these embeddings tends to zero as $b\downarrow0$ by joint Haar convergence of $Y$ and the zero-set measure bound. Joint convergence follows from Bilu's theorem on each nontrivial character, as in the same distribution estimates. Take the sequence limit, then let $b$ decrease to zero, divide the resulting bounds by $j$, and finally let $j$ tend to infinity. This proves (11).

### Distribution of the logarithmic losses

Write $`D_F=d^{-1}\ln|N(F(Y))|\ge0`$. If $`a_i`$ has a unique minimum at $`i_0`$, that minimum is zero after cancellation and all the other terms of (8) are divisible by $F(Y)$. Thus $F(Y)$ divides $`A_{i_0}(Y)`$ as algebraic integers. The finite line of (11) gives $`D_F=o(1)`$. For a unique minimum of $`b_i`$ use (8) at the inverse conjugate, since $\xi$ is reciprocal.

Pass to a subsequence on which every $`D_F`$ converges, writing its limit as $`d_F`$. These quantities are bounded by the mean positive log, which is $`O_F(1+Mh)`$. With a common threshold $`B_0\to\infty`$ chosen sufficiently slowly, put

~~~math
                    S_F=(-\ln|F(Y)|-B_0)_+ .
~~~

Here and below $`a_+=\max(a,0)`$. At the archimedean embeddings,

~~~math
 \mathbb E S_F\to m(F)-d_F,\qquad
                  B_0\Pr\{S_F>0\}\to0 .                              \tag{12}
~~~

For fixed threshold the expectation of the truncated logarithm tends to its Haar integral. Its positive tail beyond a fixed bound for the torus costs $`O_F(Mh)`$ by the Laurent coefficient bound. Now let the threshold tend to infinity using integrability of the torus logarithm. The same integrability gives the probability estimate by first choosing thresholds at continuity points of the finitely many distributions. A diagonal choice gives (12). Also $`\mathbb E\min(S_F,S_G)\to0`$ for distinct representatives by (11).

Set $`X=-\ln|z|/h`$. Then $`\mathbb E X_+=\mathbb E(-X)_+=1`$. For each $F$, assign mass $`S_F/d`$ to the real number $`\lambda=X/S_F`$ at each embedding with $`S_F>0`$. These finite measures have bounded masses and first absolute moments at most two. Pass to simultaneous weak limits by tightness. Their masses are given by (12). The measures are unchanged in the limit if one keeps at each embedding only a factor with largest $`S_F`$, breaking ties arbitrarily. Indeed the discarded mass is bounded by the sum of the pairwise overlaps, which tends to zero. For these disjoint choices the sums of the positive and negative first moments are each at most one by the two identities for $X$. Lower semicontinuity gives both inequalities of (10) in the limit.

It remains to locate these limits. With respect to the measures weighted by $`S_F/d`$ we have

~~~math
      \frac{-\ln|F(Y)|}{S_F}\to1,\qquad
      \frac{\ln|B(Y)|}{S_F}\to0                                      \tag{13}
~~~

in measure, for every fixed integral Laurent polynomial $B$ coprime to $F$. The first assertion follows from the probability estimate in (12). For the second, the positive log is at most $`O_B(1+M h |X|)`$, giving an integral of the positive ratio bounded by $`O_B(\Pr\{S_F>0\}+Mh)`$. For the negative log the integral of the ratio capped at one is $`\mathbb E\min(S_F,\ln^-|B(Y)|)`$. This tends to zero by (11) on the event where both moduli are below any fixed small $b$, followed by $b\downarrow0$. On its complement it is at most $`(-\ln b)\Pr\{S_F>0\}`$ eventually.

Apply (13) to the cofactors of $F$ in the $`A_i`$ and $`A_i^\iota`$. For bounded $\lambda$ the negative log moduli of the terms in (8), divided by $`S_F`$, differ from $`a_i+\lambda t_i`$ by quantities tending to zero in the weighted measure. At $\xi^{-1}$ they similarly approach $`b_i-\lambda t_i`$. Also $`S_F`$ tends to infinity in the weighted measure since $`\Pr\{S_F>0\}\to0`$. On any compact interval on which one minimum is unique with a fixed positive separation, a single term would dominate the sum of all the others outside a set of weighted mass tending to zero. This contradicts the corresponding equation. Covering the complement of (9) by such neighborhoods proves the asserted support. The limiting point masses are the weights in (10).

Finally suppose the specialized roots of $F$ lie in the closed disk apart from possible Laurent monomial factors, and $F^\iota$ is coprime to $F$. For $`|z|\ge1`$,

~~~math
                     |F^\iota(Y)|\le |F(Y)|\exp(O_F(M\ln|z|)).
~~~

To see this, clear the monomial and use $`|1-\overline a z|\le|z-a|`$ for each root $a$ with $`|a|\le1`$, pairing conjugate roots. The monomial and degree cost $`O_F(M)`$ in the exponent. Thus at bounded negative $\lambda$ the second assertion of (13) with $B=F^\iota$ contradicts the first, since $Mh\to0$. This deletes those slopes. The other root restriction follows on replacing $z$ by $1/z$ and applying the same comparison to $F^\iota$.

For instance, in (1) with $v h\to t>0$ and $(w-2v)h$ tending to a strictly positive finite limit, the exponents of $1+Qy$ in the four blocks are $(1,0,1,1)$. Its only possible positive slope is $1/t$. Its mass is $\ln Q$ and the negative slopes are excluded. Hence (10) gives $t\ge\ln Q$, the same lower bound as (3). The additional bounded quotient in (4) is what rules out this family even when the slope inequalities alone permit it.
