# A growing prime stride cutoff at a degree record

Use the [prime stride experiment](a-summable-loss-for-prime-strides-inside-one-word.md). Let $`S_N(x)`$ be the natural log of the number of distinct subset sums of the first $N$ powers of $x$, starting at one. Put

~~~math
       s=S_N(x)/N,\qquad R=\ln(1/s),\qquad
       L_q=1-\frac{S_{\lceil N/q\rceil}(x^q)}{S_N(x)} .
~~~

Use $2N$-bit primes $p$ and $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. Sums indexed by $q$ below are over primes.

## An Abel estimate at a scale chosen from the same input

**Theorem.** Suppose uniform exponential growth fails. There is an absolute $C$ such that for every sufficiently small $\epsilon>0$, at every sufficiently large $N$ a positive fraction of the primes admit one eligible $x$ with

~~~math
         s<\epsilon,\qquad |S_{2N}(x)/S_N(x)-3/2|<\epsilon,
~~~

and, simultaneously,

~~~math
 \boxed{\displaystyle
   \sum_{q\le1/s}\frac{L_q}q\le C,\qquad
   \sum_q\frac{q^{-t}-q^{-2t}}q L_q
         \le C\left(t+\frac1{tR}\right)\quad(0\lt t\le1).}                \tag{1}
~~~

The same inputs satisfy an estimate on an interval determined by the observed rate,

~~~math
                \sum_{R\lt q\le R^2}\frac{L_q}q
                            \le C\frac{\ln R}R .
~~~

The fraction of primes can depend on $\epsilon$. The second estimate gives $O(R^{-1/2})$ at the single input-dependent parameter $t=R^{-1/2}$. It controls every choice $t\to0$ with $tR\to\infty$. The first bound reaches the point where the number of selected positions starts forcing a loss.

In particular either of the following lower bounds, however slowly $g(R)$ tends to infinity, would imply uniform growth. For arbitrarily large $N$ require on all eligible inputs with $s$ sufficiently small and doubling ratio in any fixed open neighborhood of $3/2$ that

~~~math
    \sum_{q\le1/s}\frac{L_q}q\ge g(R)
    \quad\text{or}\quad
    \sum_q\frac{q^{-1/\sqrt R}-q^{-2/\sqrt R}}qL_q
                          \ge \frac{g(R)}{\sqrt R}.
~~~

Likewise a lower bound $g(R)(\ln R)/R$ on the indicated interval suffices. One may discard a vanishing fraction of primes. Conversely under uniform growth $s$ is bounded below by subadditivity at $2N$. The lower bounds for arbitrarily small $s$ remain open.

The proof quantifies [the pooling of powered layers](the-loss-on-arbitrary-families-of-rough-strides.md#pooling-all-the-layers) for products of strides growing as a power of the reciprocal rate. Two points matter for uniformity. The loss from changing the cap is charged using the largest individual stride, even when their product is much larger. In removing cyclotomic factors, a low rank matrix replaces the extraction of a common divisor from exponentially many possibilities.

## The algebraic inputs

Use the [records and widths (4)–(6)](a-single-square-root-for-all-coprime-strides.md#choosing-a-width-where-the-excess-and-the-linear-term-agree) under failure of growth. Write $P$ for the minimal polynomial of the record unit $\alpha$, of degree $d$, and $`P_j`$ for the minimal polynomial of $\alpha^j$. Every positive power has degree $d$. For a monic integral polynomial $A$ with unit constant coefficient write $`d_A=\deg A`$, $`H_A=\ln M(A)`$, and $`E_A(v)`$ for the log Euclidean volume of its first $v$ coefficient shifts minus $`vH_A`$. Use these data also for the polynomial one, with all three quantities zero.

Write $`H=H_P\to0`$, $L=\ln(1/H)$, and let $H'\sim H$ be the least positive log measure of a unit of degree at most $\lfloor d(\ln d)^5\rfloor$. Then $`H_{P_j}=jH`$. With $n$ the first positive even length having $`S_n(\alpha)\le n(H+(1-\tau)H')`$ for $\tau=L^{-1/2}$, put $T=nH$. The cited estimates give

~~~math
 n\ll d(\ln d)^4,\quad
 S_n(\alpha)\sim 2T,\quad S_{2n}(\alpha)\sim 3T,\quad
 E_P(n)\ll T.
~~~

Also $d\ln(2n/d)\ll T/L$ by the [fourth root bound (1)](the-second-term-in-the-fourth-root-bound.md). Indeed $n/d\to\infty$ and $nH/d\gg(n/d)^{1/4}$ imply $n/d\gg H^{-4/3}$. We work first with these algebraic inputs. Set

~~~math
                   K=H^{-1/10000}.
~~~

For any nonempty set $\mathcal Q$ of distinct primes with $`M=\prod_{q\in\mathcal Q}q\le K`$, put $Y=\max(L,\max\mathcal Q)\le K$ for all sufficiently late records. We will prove, with absolute constants,

~~~math
        \sum_{q\in\mathcal Q}L_q(n,\alpha)
             \ll 1+|\mathcal Q|\frac{\ln Y}L .                        \tag{2}
~~~

The restriction on the **product** permits pooling at one common power. We later remove this restriction from the sums in (1).

## A common cap for comparing multiplicities

On the circle use the kernel $`V(x)=-\ln|1-e^{2\pi i x}|`$, the pairing $`B(f,g)=\int(V*f)g`$ and $`\|f\|^2=B(f,f)`$. Its Fourier expression is $`\sum_{j\ge1}|\widehat f(j)|^2/j`$. Let $`\mu_A`$ be the sum of the Poisson probabilities at the folded roots of $A$, reflecting outside roots in the circle and using point masses at boundary roots. At total cap $`b>d_A`$ write

~~~math
       J_A(b)=\max_{0\le v\le b,\ \int v=d_A}
                      (B(\mu_A,v)-\tfrac12\|v\|^2).
~~~

Use $`v_A=v_A(b)`$ for the optimizing density. The [circle estimates (4)–(5)](superadditivity-of-the-toeplitz-obstacle-and-binary-growth.md#comparing-the-obstacles-at-a-common-cap) give a nonnegative obstacle $`\psi_A`$ with mean $`\bar\psi_A`$ satisfying

~~~math
   V*(\mu_A-v_A)=\psi_A-\bar\psi_A,\qquad
   E_A(b-d_A)\le J_A(b)
       =(b-d_A)\bar\psi_A+\tfrac12\|v_A\|^2
                  \le E_A(b-d_A)+d_A/2                              \tag{3}
~~~

for integer $b$. The potential inequality $`V*v_A\le V*\mu_A+\bar\psi_A`$ holds everywhere, as in [the quotient estimates (2)–(4)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials).

For an integral coprime pair $A,B'$ the folded resultant gives
$`B(\mu_A,\mu_{B'})\le d_A H_{B'}+d_{B'}H_A`$. For rotating the roots of one polynomial relative to another, the same bound after summing over a full Galois orbit applies if the rotated product is integral and coprime to the first. Write $`\pi_m`$ for pushforward by multiplication by $m$ in turns. It preserves nonnegativity and the density cap. Write $A^{[m]}$ for the polynomial obtained by powering roots with summed multiplicities. Then

~~~math
 \begin{aligned}
    V*(\mu_{A^{[m]}}-\pi_m v_A)&=m(\pi_m\psi_A-\bar\psi_A),
    \\ B(\mu_{F(X^m)},v_A)&=B(\mu_F,\pi_m v_A).
 \end{aligned}                                                       \tag{4}
~~~

Both follow from the Fourier coefficients, including the factor $m$ in the first identity. The first potential comparison holds pointwise as an inequality from averaging over the $m$ preimages.

We need a finite-error sorting inequality at the same cap. Let $G$ and $U$ be the gcd and lcm of $A,B'$ and $`b>d_U`$. Then

~~~math
       J_U(b)+J_G(b)
          \le J_A(b)+J_{B'}(b)+d_A H_{B'}+d_{B'} H_A .                \tag{5}
~~~

Indeed first contract all folded roots by the same factor less than one. For the resulting smooth source $\mu$, the maximum is

~~~math
  \tfrac12\|\mu\|^2-
     \sup_{g\ge0}\left(\int(\mu-b)g-
                       \langle g,|D_\theta|g\rangle_{L^2}\right),
~~~

where $g$ ranges over real $H^1$ functions and $`|D_\theta|`$ has multiplier $`|j|`$. To see this, the optimizer in the supremum is the obstacle $\psi$ from (3). We have $`2|D_\theta|\psi=\mu-v`$ and $v=b$ wherever $\psi>0$. Expanding at $\psi$ gives a linear term $\int(v-b)(g-\psi)\le0$ and a nonpositive quadratic term. The optimum is $`\langle\psi,|D_\theta|\psi\rangle_{L^2}=\tfrac12\|\mu-v\|^2`$, as asserted.

The two suprema for $U,G$ have sum at least the sum for $A,B'$. Test with the maximum and minimum of the latter two obstacles. The linear terms can only increase, since the two sources have the same pointwise sum after sorting and $`\mu_U`$ dominates both original sources. The sum of the Dirichlet costs cannot increase. This follows by sorting the two function values at each point, which decreases the sum of squared pairwise differences between points, then using the positive Poisson difference quotients for $`|D_\theta|`$. The change in the two half squared norms of the sources is exactly $`B(\mu_{A/G},\mu_{B'/G})`$. The latter converges to the folded pairing as the contraction goes to one since the polynomials are coprime. The maxima converge by $L^2$ convergence of the potentials against densities with a fixed cap. Applying the resultant proves (5).

## Uniform removal with a growing number of factors

Fix $q\in\mathcal Q$, $w=\lceil n/q\rceil$ and $`s_q=S_w(\alpha^q)\le S_n(\alpha)`$. By [the collision estimate (1)](the-collision-bound-with-a-single-logarithm.md#ordinary-collision-cost-at-the-short-length) applied to $`P_q`$, there is a monic integral multiple $F$ of $`P_q`$ with unit constant coefficient such that

~~~math
     d_F\ll T/L,\qquad
     wH_F+E_F(w-d_F)\le s_q+O(T/L),\qquad H_F\lt q(H+H').               \tag{6}
~~~

Indeed the negative log binary collision probability is at most $`s_q`$ by Cauchy–Schwarz, so the rate is at most $2qH$ and its negative logarithm is $\gg L$. The exponential error in the cited estimate is $o(T/L)$ uniformly. Our choice of $\tau$ absorbs $O(T/L)$ in the strict measure bound. In particular $`d_F`$ is within the degree cutoff for $H'$.

Use the integer caps

~~~math
       b=\lfloor nY^{-200}\rfloor,\qquad
       u=\lfloor nY^{-60}\rfloor,\qquad
       a=\lfloor nK^{-500}\rfloor .
~~~

Thus $a\le b$, $a\gg K^{9500}T$ and $b/u\ll Y^{-140}$. We claim there is a divisor $`D=P_q B_q`$ of $F$ with no cyclotomic roots such that

~~~math
                J_D(4b)\le E_F(w-d_F)+O(T/L).                        \tag{7}
~~~

Here the number of nontorsion irreducible factors may grow with the record. We give the quantitative version of [the removal argument (4)–(7)](removing-the-cyclotomic-part-in-the-presence-of-several-small-factors.md#the-layers-outside-a-full-substitution).

Put $`s_0=\lceil5Y\rceil`$ and use auxiliary primes $p$ in $[Y^{40},Y^{41}]$. With multiplicity there are at most $`H_F/H'<s_0`$ nontorsion factors. Let $`D_p`$ consist of all such factors except the full substitutions $`R_0(X^p)`$, and set $`U_p=F/D_p`$. In particular $`P_q`$ survives because powering the roots of $`P_q`$ preserves their degree. For each nonfull irreducible factor $R$ with root $\beta$ the fiber degree $`e=[\mathbb Q(\beta):\mathbb Q(\beta^p)]<p`$ is at most $`H_R/H'`$. Indeed the relative norm $z$ satisfies $z^p=(\beta^p)^e$. Bézout yields a $p$-th root of $\beta^p$ in that smaller field generating it, of log measure $`H_R/e`$. Thus the sum of the fiber degrees with repetitions is less than $`s_0`$.

Use the $p$ powered layers $`G_i`$ of $F$, taking at each point the $`i`$th largest multiplicity among its $p$ preimages, including zeros. These are monic integral polynomials by Galois invariance. All layers $`G_{s_0+1},\ldots,G_{p-1}`$ agree, say with $J$. Full substitutions contribute equally to all layers, the other nontorsion factors contribute only to the first $`s_0`$, and at least $p-1$ preimages of a primitive $`r`$th root have order $pr$. By [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) with block width $2u$,

~~~math
 \begin{aligned}
    \sum_{i=1}^p E_{G_i}(u)
          &\le E_F(2pu)+p d_F H_F\ll T,
    \\ E_J(u)+d_J&\ll T/p,\qquad
    E_{J(X^p)}(u)\le p E_J(u)\ll T .
 \end{aligned}                                                       \tag{8}
~~~

Here $`2pu\le w-d_F`$, $`\sum_i d_{G_i}=d_F`$ and the last inequality splits the shifts by residues modulo $p$.

Discard primes with $`p\lambda_R=\lambda_{R'}`$ for any two nontorsion factors of $F$, where $`\lambda_R=H_R/d_R`$. This costs at most $`s_0^2`$ primes and ensures $`D_p,D_p^{[p]}`$ are coprime. Retain $m=\lfloor Y^{37}\rfloor$ primes for which the $`D_p^{[p]}`$ are pairwise coprime. Indeed a prime conflicts with at most $`s_0^2`$ others by comparing $`p\lambda_R`$ with $`p'\lambda_{R'}`$, so greedy selection works by the prime number theorem.

For each retained prime the [layer identity (5)](removing-the-cyclotomic-part-in-the-presence-of-several-small-factors.md#a-cancellation-yielding-bounded-excess) is

~~~math
     \frac{D_p(X)}{D_p^{[p]}(X)}
       =\frac{F(X)J(X)^{s_0+1}}
                {G_1(X)\cdots G_{s_0}(X)G_p(X)J(X^p)} .
~~~

Consequently

~~~math
          J_{D_p}(u)+J_{D_p^{[p]}}(u)+J_{U_p}(u)\ll Y^2 T .           \tag{9}
~~~

For details, every term on the right has maximum at cap $u$ bounded by $O(T)$ by (3), (6), (8). If $A,B'$ are the numerator and denominator on the left, pair $`\mu_A-\mu_{B'}`$ with $`v_A(u)`$. By coprimality and (3) the result is at least $`J_A(u)-d_A H_{B'}-d_{B'}(H_A+\bar\psi_A)\ge J_A(u)/2-o(T)`$ since $`d_{B'}\ll T`$ and $`H_{B'}\ll Y^{42}H`$. Each of the $O(Y)$ signed terms on the right has pairing in absolute value $`O(\sqrt{J_A(u)T}+T)`$ by (3) and Cauchy–Schwarz. This proves the bound for $A$, and likewise for $B'$ by reversal. Testing $`\mu_{U_p}=\mu_F-\mu_{D_p}`$ against its optimizer gives the same bound for $`U_p`$.

Let $`v_p=v_{D_p}(4b)`$ and $`Z_p=\pi_p v_p`$. By (4) we have

~~~math
        V*Z_p\le V*\mu_{D_p^{[p]}}+p\bar\psi_{D_p}(4b).
~~~

In particular $`\|Z_p\|^2\ll Y^2 T`$ by using $`Z_p`$ itself in $`J_{D_p^{[p]}}(4b)`$, and $`B(Z_p,Z_{p'})\le O(TY^{-150})`$ for distinct primes by the resultant. Indeed $`p\bar\psi_{D_p}(4b)\ll Y^{43}T/b`$ and $`H_{D_p^{[p]}}\ll Y^{42}H`$ where $H\le Y^{-10000}$. The Gram matrix of the $`Z_p`$ has operator norm $O(Y^2 T)$. The upper bounds on its entries suffice for vectors with nonnegative coordinates as $m\le Y^{37}$. For arbitrary real coefficients split the linear combination into its two signs and use the triangle inequality.

For the next averaging step the polynomials $`U_p`$ need not agree. The matrix

~~~math
                       A_{p,r}=B(\mu_{U_p},Z_r)
~~~

has rank at most $`s_0+1`$. Its row sources lie in the span of the common cyclotomic part and the nontorsion irreducible factors. Replacing $`\mu_{U_p}`$ in each row by $`v_{U_p}(u)`$ changes each entry by $O(TY^{-130})$, by (3), (9) and $`0\le Z_r\le4b`$. The new rows have squared Euclidean norm $O(Y^4 T^2)$ by the Gram operator bound and (9). Hence the original matrix has Frobenius norm $`O(\sqrt m\,Y^2T)`$, giving

~~~math
      |\mathop{\mathrm{tr}} A|
             \le\sqrt{s_0+1}\,\|A\|_{\rm F}
             \ll \sqrt{mY}\,Y^2T.
~~~

This uses Cauchy–Schwarz on the nonzero singular values. Some $p$ therefore has $`A_{p,p}\ge-O(T/Y)`$.

Finally $`W=U_p(X^p)J(X^p)/U_p(X)`$ is a polynomial coprime to $`D_p`$ by the [divisibility check preceding (7)](removing-the-cyclotomic-part-in-the-presence-of-several-small-factors.md#many-primes-retaining-the-same-divisor). Its degree is $O(Y^{41}T)$ and its log measure $O(Y^{42}H)$. Using the resultant against $`v_p`$ and then (4),

~~~math
      B(\mu_{U_p},v_p)
            \ge A_{p,p}+B(\mu_J,Z_p)-O(T/Y)\ge -O(T/Y).
~~~

Indeed $`B(\mu_J,Z_p)\ge B(v_J(u),Z_p)-d_{D_p}\bar\psi_J(u)\ge-O(YT/\sqrt p+T/Y)`$ by (3) and (8). Test $`J_F(w)`$ with $`v_p+d_{U_p}`$, adding the constant density. Its value is $`J_{D_p}(4b)+B(\mu_{U_p},v_p)`$. Since $`4b+d_{U_p}\le w`$ and $Y\ge L$, (3) and (6) give (7) with $`D=D_p`$.

## Charging a stride at the larger cap

Let $`v=v_P(b)`$, $`Z=\pi_M v`$. At the original width the [projected cube bound (5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives

~~~math
       S_n(\alpha)\le T+J_P(n)+O(d\ln(2n/d))
                    \le T+\tfrac12\|v\|^2+O(T(\ln Y)/L).             \tag{10}
~~~

Indeed the cube projects into a ball of radius $\sqrt n/2$ in dimension $d$. For the second inequality use [the angular estimates (6), (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) at $b-d,n-d$. We have $`J_P(n)\ll T`$, $\ln((b-d)/d)\gg L$ and $\ln(n/b)=O(\ln Y)$. In particular $`\|v\|^2\ll T`$.

For every divisor $r>1$ of $M$ the sum over primitive $`r`$th rotations of $B(v,v^\zeta)$ is bounded above by

~~~math
       \varphi(r)\big(2dH+2d\bar\psi_P(b)\big)\ll T K^{-100}.
~~~

Here $v^\zeta$ denotes rotation by the argument of $\zeta$. Use (3) on each side and the resultant against the integral product of the rotated polynomials, coprime to $P$ because powering preserves degree. The norm $`\|\pi_m v\|^2`$ is the sum of $B(v,v^\zeta)$ over all $`m`$th roots of unity by Fourier expansion. Nonnegativity at $M$, grouping by exact order, now gives

~~~math
      \|Z\|^2\ll T,\qquad
      \sum_{q\in\mathcal Q}(\|v\|^2-\|\pi_q v\|^2)\ll T.             \tag{11}
~~~

For each $q$ take $`D=P_q B_q`$ as in (7). We have $`H_{B_q}<qH'`$ by (6) and $`J_{B_q}(b)\ll T`$. For the latter bound, $`J_{P_q}(b)\ll T`$ follows by interleaving at width $2b$ for $P$ with stride $q$, since $2qb\le n$. Then test the signed difference $`\mu_D-\mu_{P_q}`$ as in (9) using (7).

Use the trial density $`\pi_q v+v_{B_q}(b)`$ in $`J_D(4b)`$. By (4) the potential of $`\mu_{P_q}-\pi_q v`$ is at least $`-q\bar\psi_P(b)`$. Expanding the quadratic expression gives

~~~math
 \begin{aligned}
       J_D(4b)\ &\ge\ \tfrac12\|\pi_q v\|^2
                     +J_{B_q}(b)+B(\mu_{B_q},\pi_q v)
                        -q d_D\bar\psi_P(b),
  \\ S_n(\alpha)-s_q+J_{B_q}(b)
      &\le \tfrac12(\|v\|^2-\|\pi_q v\|^2)
          -B(\mu_{B_q},\pi_q v)+O(T(\ln Y)/L).
 \end{aligned} \tag{12}
~~~

For the second line combine (6), (7), (10) and $`wH_F\ge wqH\ge T`$. The term $`q d_D\bar\psi_P(b)`$ is $O(T K^{-100})$ by (3). The cost of changing widths here involves $\ln Y$, even though we next go down to a much smaller cap.

## Pooling the charges at a common power

Put $`m_q=M/q`$. Let $`G_{q,i}`$, $`1\le i\le m_q`$, be the powered layers of $`B_q`$ at power $`m_q`$, including trivial layers. By interleaving at block width $2a$,

~~~math
      \sum_i J_{G_{q,i}}(a)
                    \le J_{B_q}(b)+O(T/L).                          \tag{13}
~~~

In detail, their degrees sum to $`d_{B_q}\ll T/L`$ and (3) costs at most half this amount. The sum of excesses is at most $`E_{B_q}(2m_q a)+m_q d_{B_q}H_{B_q}`$, with $`2m_q a\le b-d_{B_q}`$. The second term is negligible.

Set $`c(F)=-B(\mu_F,Z)`$, which is additive under multiplication. Every layer is coprime to $`P_M`$. Indeed a root $\beta$ of $`B_q`$ with $`\beta^{m_q}`$ a conjugate of $\alpha^M$ would have degree at least $d$ and absolute logarithmic height $qH/d$, contradicting $`H_{B_q}<qH'`$. Thus $`G_{q,1}(X^{m_q})/B_q(X)`$ is a polynomial coprime to $`P_q`$. By the resultant against $`\pi_q v`$ using (4),

~~~math
          -B(\mu_{B_q},\pi_q v)\le c(G_{q,1})+O(T K^{-100}).          \tag{14}
~~~

All estimates below of this error size use only degrees $O(K^4T)$, log measures $O(K^4 H)$, $a\gg K^{9500}T$ and $`\bar\psi_P(b)\ll T/b`$. In particular $c(F)\ge-O(T K^{-100})$ for any such integral $F$ coprime to $`P_M`$.

Sort all layers into $`U_1,\ldots,U_J`$, decreasing separately at each irreducible multiplicity. A fixed sequence of at most $J^2$ pairwise lcm and gcd comparisons suffices, for instance insertion sort. We have $J\le K^2$ and the total degrees and log measures are $O(KT)$ and $O(K^2H)$ respectively, preserved by sorting. Thus (5) at cap $a$, summed with (13), gives

~~~math
   \sum_j J_{U_j}(a)\le Z_0+O(|\mathcal Q|T/L),\qquad
                      Z_0=\sum_{q\in\mathcal Q} J_{B_q}(b).          \tag{15}
~~~

Here is the multiplicity count for distinct prime strides. Suppose an irreducible factor with root $\gamma$ occurs in first layers at $r$ primes with multiplicity at least $h\ge1$ in each. For each such $q$, choose $\beta$ with $`\beta^{m_q}=\gamma`$ of multiplicity at least $h$ in $`B_q`$. Then $\gamma$ has no $`q`$th root in $\mathbb Q(\gamma)$. Otherwise combining this root and $\beta$ by Bézout, since $`(q,m_q)=1`$, produces an $`M`$th root of $\gamma$ in $\mathbb Q(\beta)$. Its log measure is at most $`H_{B_q}/q<H'`$, impossible at degree at most $`d_{B_q}`$.

For each other such prime $l$ the extension $\mathbb Q(\beta)/\mathbb Q(\gamma)$ contains an $`l`$th root of $\gamma$ since $`l\mid m_q`$. Thus its degree is divisible by $l$, by taking norms and using Bézout again. This degree is at least $2^{r-1}$. All the conjugates over $\mathbb Q(\gamma)$ have the full multiplicity, so in the pooled list at least $r2^{r-1}$ layers reach threshold $h$. Consequently at every irreducible factor

~~~math
       \sum_q\mathop{\mathrm{mult}} G_{q,1}
                    \le\sum_{j=1}^J\frac2j\mathop{\mathrm{mult}} U_j .
~~~

Here and in this pooling step the sum over $q$ is restricted to $\mathcal Q$. We summed over $h$ and used $`\sum_{j\le r2^{r-1}}2/j\ge r`$ for $r\ge1$.

The multiplicity difference is nonnegative and supported on factors coprime to $`P_M`$. The lower estimate for $c$ after (14) holds also for rational nonnegative multiplicities with the same total degree and measure bounds, by linearity of the resultant estimate after clearing denominators. Hence

~~~math
 \begin{aligned}
       \sum_q c(G_{q,1})
          &\le \sum_{j=1}^J\frac2j c(U_j)+O(T K^{-100})
          \\ &\le \|Z\|\left(2\sum_j J_{U_j}(a)
                            \sum_{j\ge1}\frac4{j^2}\right)^{1/2}
                        +O(T K^{-90})
          \\ &\le Z_0+O(T+|\mathcal Q|T/L).
 \end{aligned}                                                       \tag{16}
~~~

For the middle inequality (3) gives $`c(U_j)\le-B(v_{U_j}(a),Z)+d\bar\psi_{U_j}(a)`$. The total error is negligible by (15) since $`Z_0\ll KT`$. This one-sided comparison works even though $Z$ came from the larger cap $b$. The last line uses (11), (15) and the quadratic inequality for a product. Summing (12) with (11), (14), (16) cancels $`Z_0`$ and proves (2).

## Removing the restriction on the product of the primes

For $2\le y\le K$ take the $r=\lfloor\ln K/\ln y\rfloor$ largest losses at primes at most $y$, or all such losses if fewer. Their product of **strides** is at most $K$. When there are more than $r$, (2) bounds each remaining loss by $O(1/r+(\ln y+\ln L)/L)=O((\ln y+\ln L)/L)$. Moreover the sum over the selected primes in excess of a sufficiently large constant times $(\ln y+\ln L)/L$ is bounded. Indeed apply (2) to the sublist exceeding that threshold. Thus with an absolute $`C_0`$,

~~~math
     \sum_{q\le y}\left(L_q(n,\alpha)-C_0\frac{\ln y+\ln L}L\right)_+
                           \ll1\qquad(2\le y\le K).                  \tag{17}
~~~

The prime $2$ alone costs $O(1)$ in the first sum of (1) and $O(t)$ in the second. For $Q=2^{2^k}$, $k\ge0$, apply (17) at $y=\min(Q^2,K)$ if $`Q<K`$. Since $`\sum_{Q<q\le Q^2}1/q\ll1`$ by the prime number theorem and partial summation,

~~~math
    \sum_{Q\lt q\le y}\frac{L_q(n,\alpha)}q
                  \ll \frac1Q+\frac{\ln Q+\ln L}L .                 \tag{18}
~~~

Summing these geometric scales costs $O(1)$, including $O((\ln L)^2/L)$ from the last term. For the Abel estimate multiply (18) by $`O(t\ln Q\,e^{-t\ln Q})`$. The terms $1/Q$ cost $O(t)$. For $z=t\ln Q$ use $\sum z e^{-z}+\sum z^2 e^{-z}\ll1$ along a geometric sequence. The other terms cost $O(1/(tL)+(\ln L)/L)$, with $(\ln L)/L\ll t+1/(tL)$. This proves both bounds through $K$, with $L$ in place of $R$.

## Returning to $2N$-bit primes

Increase $n$ to the next multiple of $`\prod_{q\le K}q`$. This adds at most $\exp(O(K))=d^{o(1)}$ positions since $H\gg(\ln d)^{-3}$ by [the degree bound (3)](the-second-term-in-the-fourth-root-bound.md). Each log count including at twice the width changes by $O(d^{o(1)})$. As $T\gg d$, all losses through $K$ change by $o(K^{-2})$ uniformly. The rate is still asymptotic to $2H$ and the doubling ratio tends to $3/2$.

Fix one sufficiently late record and apply [the repetition and reduction argument](a-summable-loss-for-prime-strides-inside-one-word.md#the-count-in-one-prime-cycle) to this **finite** list. For every sufficiently large $N$ a positive fraction of the primes have one eligible input with all losses through $K$ approximated to within $K^{-2}$, with $`H<s<3H`$ and the required restrictions. The approximation changes the two estimates through $K$ by at most $O(1)$ and $O(t)$ respectively, using $q^{-t}-q^{-2t}\le t\ln q$. We have $R=L+O(1)$. The interval estimate follows directly from (17) at $y=2L^2\le K$ since $[R,R^2]\subset[L/2,2L^2]$, the sum of reciprocals on the latter interval is bounded and each reciprocal costs at most $2/L$.

The remaining primes to $1/s$ have bounded reciprocal sum since $\ln K=L/10000$. For the Abel sum all primes above $K$ together contribute at most

~~~math
        \sum_{q>K}q^{-1-t}
          \ll \sum_{k\ge0}\exp(-2^k t\ln K)
          \ll \frac1{t\ln K}.
~~~

The first estimate uses the same reciprocal sum bound on intervals from $Q$ to $Q^2$, and the last uses $e^{-z}\le1/z$. This completes (1). No lower bound on the proportion of primes uniform in the chosen record is needed.
