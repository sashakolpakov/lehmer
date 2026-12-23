# How many bands must carry the multiples of a short list?

Let $P$ be the minimal polynomial of a nontorsion algebraic unit of degree $d$, with no root of unity among ratios of distinct conjugates. Use

~~~math
  H=\ln M(P),\qquad Z=H^{-1/3},\qquad J=\ln d,\qquad L=1+\ln(1/H),
  \qquad s_k=\sum_{P(z)=0}\left(\frac{z}{\max(1,|z|)^2}\right)^k,
  \qquad S_I(K)=\sum_{\substack{k\le K\\ k\in I}}\frac{|s_k|^2}{k}.
~~~

Write $S(K)$ for the full sum. Take $H\to0$. In particular $Z\ll J$ by the [degree estimate](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights). Consider integers $C d/Z\le K\le d$, with the absolute $C$ large enough for the [lower bound (3)](which-multiples-must-carry-the-angular-energy.md#partial-sums-and-abel-weights)

~~~math
                 S(K)\gg d Z\ln(KZ/d)\gg d^2/K.
~~~

The [multiples theorem (2)](which-multiples-must-carry-the-angular-energy.md#deletion-at-every-cutoff-down-to-the-first-angular-scale) forces energy at large multiples of indices carrying appreciable energy on a short list. Here we bound the part of this interaction that can come from **any prescribed bands**, including bands selected separately for each starting index. The gain for $h$ bands is $h/\ln d$ in squared norm. We also give the consequence for [simultaneous prime correlations](#simultaneous-correlations-at-a-prime-and-its-multiples).

## An upper bound for the original traces

Fix $`0<\eta<1`$. Choose a set $I$ of positive integers with $`\sum_{k\in I}k\le d^{1-\eta}`$ and put $\rho=\eta/16$. For each $k\in I$ prescribe at most $h\ge1$ intervals of the form $[u,2u)$, with arbitrary $u>0$, and a set of primes $`\mathcal P_k`$ with

~~~math
                    \sum_{p\in\mathcal P_k}\frac{\ln p}{p}\le h .
~~~

Let $E$ consist of all $l\le K$ outside $I$ which can be written as $l=km$ with $k\in I$ and

~~~math
     m\ge d^\rho,\qquad
     m\text{ outside the prescribed intervals at }k,\qquad
     m\text{ squarefree},\qquad
     p\mid m\ \Longrightarrow\ p\notin\mathcal P_k
                        \quad(p\text{ prime}).
~~~

All choices can depend on the moments. Then

~~~math
 \boxed{\begin{aligned}
 S_I(K)\ll_\eta\ &S_E(K)+\frac{h}{J}S(K)
  \\ &+\min\left\{
       d\left(L+\sqrt{HJ}\right),
       \ \frac{L^2}{J}S(K)+\sqrt{dHL S(K)}
                        \right\}.
 \end{aligned}}                                                       \tag{1}
~~~

For example, all primes through $e^u$ cost $O(1+u)$ by the elementary prime upper bound. All prime divisors of $k$ cost $O(1+\ln J)$, by splitting at $J$ and using $`\sum_{p\mid k}\ln p\le J`$. Thus for $h\gg1+\ln J$ the allowed quotients can also be required to be coprime to $k$.

The last line of (1) is $o(S(K))$ by the lower bound and $L\ll\ln J$. Consequently if $`S_I(K)\ge c S(K)`$ for a fixed $c>0$, one can delete $`c'_{\eta,c}\ln d`$ bands at each $k$ and still have $`S_E(K)\gg_{\eta,c}S(K)`$. Conversely, if the remaining multiples have zero energy then

~~~math
             S_I(K)\ll_\eta d\left(h+L+\sqrt{HJ}\right),               \tag{2}
~~~

since $S(K)\ll dJ$ by the [smoothed discriminant estimate (2)](../2026-12-21/an-abel-sum-and-a-cutoff-below-the-degree.md#an-almost-constant-sum-of-positive-densities) at smoothing $1/d$. In the regime $H=O((\ln J/J)^3)$ this is $`O_\eta(d(h+\ln J))`$.

## A projection estimate at a long width

Put $T=d/H$, $N=d^6$, $`z_l=e^{-l/T}s_l/\sqrt l`$, and $`A=\|z\|_2^2`$. We use

~~~math
             A\ll \min(dJ,L S(K)).                                   \tag{3}
~~~

Indeed the smoothed discriminant estimate at $1/T$ gives $A\ll d\ln T\ll dJ$. The [translated Fejér bound (4)](which-multiples-must-carry-the-angular-energy.md#partial-sums-and-abel-weights) shows that for every $v\ge K$ the sum of $`|s_l|^2/l`$ on $`v<l\le2v`$ is $O(S(K)+d^2/K)=O(S(K))$. One uses the bound on each translated interval of length $K$, then divides by $v$. There are $O(L)$ such dyadic intervals up to $T$, and the exponential damping gives a convergent tail.

Let $\nu$ denote the sum of Poisson probabilities of the folded roots contracted by $e^{-1/T}$. Its Fourier coefficients are $`e^{-|l|/T}s_{|l|}`$ for $l\ne0$. Let $`\nu_a`$ be its pushforward by multiplication by $a$ in turns. Write $\mathcal B$ for pairing with $`-\ln|1-e^{2\pi i x}|`$ and $`C_q`$ for the sum of the point masses of order $q$ on the circle. With $`U_{ql}=c_q(l)/\sqrt{\phi(q)l}`$ the normalized matrix of Ramanujan sums, we claim for every $\mathcal Q\subseteq[1,d]$ with $`\sum_{q\in\mathcal Q}\phi(q)\le d`$ that

~~~math
        \|(Uz_{\le N})_{\mathcal Q}\|_2^2
                        \ll J\sqrt{(A+dH)dH}.                        \tag{4}
~~~

We give details of the [composite stride recursion](../2026-12-19/near-orthogonality-to-cyclotomic-directions-at-the-degree-bound.md#a-weighted-version-of-the-stride-recursion) to retain $A$ in the estimate. By [the power inequalities (7)](which-multiples-must-carry-the-angular-energy.md#testing-a-selected-family-of-cyclotomic-orders) with $\lambda=1/T$,

~~~math
 \mathcal B(\nu_a,\nu_b)\le 1_{a=b} A+2(a+b)dH,\qquad
 \mathcal B(\nu_a,C_q)\le 2a\phi(q)H .                                \tag{5}
~~~

For the last inequality use the resultant at the $`a`$th powers before contraction and then the contraction $e^{-a/T}$. The first argument works at all integer strides since the different powers have different heights and no two different roots of $P$ have torsion quotient.

For nonnegative $`u_q`$ supported on $q\le d$ write $`C_u=\sum u_q C_q`$, $`Y=\sum\phi(q)u_q^2`$, $`M=\sum\phi(q)u_q`$, $\Omega=A+dH$, and $`F_a(u)=-\mathcal B(\nu_a,C_u)`$. On any $r$ distinct positive integers $a\le V$, averaging gives

~~~math
       \frac1r\sum_a F_a(u)
                \ll \sqrt{J Y(\Omega/r+VdH)} .                       \tag{6}
~~~

In fact (5) bounds the energy of the average. Through $N$ use the [upper operator estimate (6)](../2026-12-19/iteration-of-the-angular-prime-averages.md#a-cyclotomic-measurement-and-its-operator-bound) on $U$. The rest is bounded by $`d M\sum_{l>N} e^{-l/T}/l`$, negligible since $M\le d\sqrt Y$ and $H^{-1}\ll J^3$.

Put $R=\sqrt{\Omega/(dH)}$, $`R_a=R/a^{4/5}`$ and for $a\le R^{5/4}$ set

~~~math
             D_a(u)=
    \sqrt{J Y(\Omega/R_a+aR_a dH)}+M aR_aH.
~~~

Then $`F_a(u)\ll D_a(u)`$. To see this, for a prime $p$ let $`u'_p`$ have entries $`u_{pq}`$. For every integer $`1\le b\le R_a`$,

~~~math
        F_a(u)\le F_{ab}(u)+\sum_{p\mid b}F_{ap}(u'_p)+O(ab M H).
~~~

Indeed the full pullback of $`C_u`$ by $b$ covers each order prime to $b$. Each other order is covered by the pullback of $`C_{u'_p}`$ by a prime $p$ dividing both that order and $b$. The remainder has nonnegative weights and mass $O(bM)$ since $`C_{u'_p}`$ has mass at most $M/(p-1)$. Use (5) and the product identity for the logarithmic kernel. The square sum for $`u'_p`$ is at most $Y/(p-1)$, so $`D_{ap}(u'_p)\le C_0p^{-1/10}D_a(u)`$.

For clarity, choose a large absolute $`P_0`$ and let $W$ be the product of all primes through $`P_0`$. Induct downwards in $a$. If $`R_a\le W^2`$, (6) at $a$ alone suffices with a fixed constant. Otherwise average the recursion over $`b\le R_a`$ congruent to one modulo $W$. There are at least $`R_a/(2W)`$ choices, so (6) costs $`O_W(D_a(u))`$. Each prime $`P_0<p\le\sqrt{R_a}`$ divides a choice with probability at most $`1/p+2W/R_a\le3/p`$. There is at most one prime divisor above $`\sqrt{R_a}`$. Thus the mean of $`C_0\sum_{p\mid b} p^{-1/10}`$ is at most $1/2$ for large enough $`P_0`$, using convergence of $`\sum_{j>P_0} j^{-11/10}`$. This proves the induction.

At $a=1$ use both the recursion and the opposite sign from (5). For $u$ supported on $\mathcal Q$, $M\le\sqrt{dY}$, so

~~~math
       |F_1(u)|^2\ll Y\big(J\sqrt{\Omega dH}+\Omega H\big)
                       \ll JY\sqrt{\Omega dH}
~~~

by (3). Splitting arbitrary real coefficients into their two signs and using duality gives (4), again with an exponentially small truncation error.

## A logarithmic gain on selected quotient bands

Split $I$ into $`I_a`$ with $`d^a\le k<d^{a+\rho}`$ for nonnegative multiples $a$ of $\rho$. On this block take $Q=\lfloor d^{a+3\rho}\rfloor$ and use the [inverse on selected columns](which-multiples-must-carry-the-angular-energy.md#recovering-selected-coefficients). In that notation $`B_0`$ has columns indexed by $`I_a`$, its row support satisfies the condition on $\mathcal Q$ in (4), and $`\|B_0\|_{\rm op}\ll_\eta J^{-1/2}`$. The matrix $`V=B_0^{\mathsf T}U`$ through column $N$ has norm $`O_\eta(1)`$ and

~~~math
 V_{kl}=\begin{cases}
    \sqrt{k/l}\displaystyle\sum_{r\mid l/k}\mu_{\rm ar}(r)\,
                    w(\ln(kr)/\ln Q),&k\mid l,
    \\ 0,&k\nmid l.
 \end{cases}
~~~

Here $`\mu_{\rm ar}`$ is the Möbius function and $w$ is the smooth cutoff at that link. These are identity entries when $l\le Q^{1-\rho}$, so every other nonzero entry is at $l=km$ with $m\ge d^\rho$.

Consider just such off-diagonal entries. Keep any of them for which $m$ is in the prescribed intervals at $k$, has a square prime factor, or has a prime factor from $`\mathcal P_k`$. **Any further restriction** of this matrix has operator norm

~~~math
                         O_\eta\big(\sqrt{h/J}\big).                 \tag{7}
~~~

For the proof use the [integral representation and Schur weights](which-multiples-must-carry-the-angular-energy.md#restricting-the-quotients). Put $`J_0=\ln Q`$, $t\in\mathbb R$, $`D=1+|t|`$, $r=2\sqrt D$ and $`\epsilon_p=\min(2,D\ln p/J_0)`$. At each $t$ the absolute integrand apart from a factor bounded by $`O_\eta(e^{-c_\eta |t|^{2/3}})`$ is at most

~~~math
        m^{-1/2}\prod_{p\mid m}\epsilon_p.
~~~

This uses Fourier inversion on $e^x w(x)$ and the Euler product over divisors of $m$. With Schur weights $`b_k=\prod_{p>2r}(r/\sqrt p)^{v_p(k)}`$ the weighted row contribution of $m$ is at most

~~~math
        W(m)=\prod_{p^j\parallel m}
                  \epsilon_p v_p^{\,j},
   \qquad
    v_p=\begin{cases}
              p^{-1/2},&p\le2r,
              \\ r/p,&p>2r.
          \end{cases}
~~~

Here $`v_p`$ without argument is a scalar, and $`v_p(k)`$ denotes a prime exponent. The unrestricted row and column sums are bounded by $`B(D)=\exp(O_\eta(\sqrt D\ln(2D)))`$ as at the link. Indeed the larger primes contribute at most $`1+\epsilon_p r/(p-r)`$ per prime in the row product, and $`1+\epsilon_p/(r-1)`$ per prime dividing $l$ in the column product. Use $`\sum_{p\le N}\epsilon_p/p\ll_\eta\ln(2D)`$ and $`\sum_{p\mid l}\epsilon_p\ll_\eta D`$. The primes through $2r$ cost $\exp(O(\sqrt r))$.

We show that the restricted weighted row sum is $`\ll_\eta B(D)(1+D)^4h/J`$.

* If $m$ has a factor from $`\mathcal P_k`$, the union bound over that factor costs at most $`B(D)\sum_{p\in\mathcal P_k}\epsilon_p v_p/(1-v_p)`$. Since $`v_p\le 2r/p`$ this is $`O_\eta(B(D)Drh/J)`$.
* If a prime occurs twice, the same argument costs at most $`B(D)\sum_p\epsilon_p v_p^2/(1-v_p)\ll_\eta B(D)Dr^2/J`$, by convergence of $`\sum_p(\ln p)/p^2`$.
* For the interval condition use $`1\le(\rho J)^{-1}\sum_{p^j\parallel m}j\ln p`$. For a fixed remaining factor $u=m/p^j$ the contribution of $j=1$ to the inner sum, apart from $W(u)$, is bounded by
  ~~~math
      \sum_{p:\ up\ {\rm in\ the\ intervals}}\epsilon_p v_p\ln p
                                 \ll rh,
  ~~~
  since each interval gives $\sum (\ln p)/p\ll1$ by the elementary prime upper bound. The terms with $j\ge2$ cost at most $O(r^2)$ by $`\sum_{j\ge2}j v_p^j\ll v_p^2`$. Now sum $W(u)$ for $u\le N$, with the bound $B(D)$.

The column bound is unchanged. Taking the geometric mean of the row and column bounds and integrating in $t$ proves (7). In particular the interval condition in (7) may be replaced by **any** family $`\mathcal F_k`$ of quotients satisfying $`\sup_{u\ge1}\sum_{p:\ up\in\mathcal F_k}(\ln p)/p\le h`$ with the supremum over integers.

## Descending through the blocks

Apply (4) to $`B_0^{\mathsf T}Uz_{\le N}`$, with the norm bound on $`B_0`$. This costs $`O_\eta(\sqrt{\Omega dH})`$ in squared norm. For $l\in I$ outside the current identity block the off-diagonal contributions are bounded by $`O_\eta(\sum_{a'>a}\|z_{I_{a'}}\|_2^2)`$ in squared norm. For $l\le K$ outside $I$, keep all columns in $E$ at cost $`O_\eta(S_E(K))`$. All remaining nonzero entries there satisfy (7) and cost $`O_\eta(h S(K)/J)`$.

Write $`U_*`$ for the squared cost from $`K<l\le N`$. For any band $`v<l\le2v`$ there are at most two intervals at each $k$ for $l/k$ so (7) gives a squared norm factor $`O_\eta(1/J)`$, since all these entries are off the identity for large $d$. The translated Fejér estimate gives $`\|z_{v<l\le 2v}\|_2\ll e^{-v/T}\sqrt{S(K)}`$ for $v\ge K$. The norm triangle inequality over dyadic intervals gives

~~~math
             U_*\ll_\eta \frac{L^2}{J} S(K).
~~~

Alternatively group the $O(L)$ intervals from $K$ up to $T$ in one use of (7), at cost $`O_\eta(L A/J)`$. On dyadic intervals starting at $T$ use the preceding triangle estimate with the exponential decay and $S(K)\ll dJ$. Thus also $`U_*\ll_\eta Ld`$.

The block inequality is therefore

~~~math
 \|z_{I_a}\|_2^2\ll_\eta
       \sqrt{\Omega dH}+S_E(K)+\frac hJ S(K)+U_*
                           +\sum_{a'>a}\|z_{I_{a'}}\|_2^2 .
~~~

There are boundedly many blocks in terms of $\eta$. Descending, then using (3) and $`S_I(K)\ll\|z_I\|_2^2`$, proves (1).

## Simultaneous correlations at a prime and its multiples

Assume $`H\le C_1(\ln J/J)^3`$ with fixed $`C_1`$. Let $\mathcal A$ be the primes $p$ in $[J^2/\ln J,2J^2/\ln J]$, of cardinality $m\asymp J^2/(\ln J)^2$. The elementary upper estimate used below needs just $m\gg J^2/(\ln J)^2$, which follows from the prime number theorem. For $K=d$ take the nonnegative [finite minorant weights (3)](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#a-finite-fourier-minorant-with-nonnegative-coefficients) $`w_k\le1`$. Along any sequence where $H\to0$ the following holds for the same sets as in (1),

~~~math
   \frac1{md}\sum_{p\in\mathcal A}
       \left|\sum_{\substack{k\lt d\\k\in I}}
                         w_k\frac{s_k s_{pk}}k\right|
       \ll_{\eta,C_1}
      (\ln J)\left(\frac{S_E(d)}{dJ}+
                    \frac{h+\ln J}{J}\right)^{1/2}.                  \tag{8}
~~~

For the proof let $`v_p(k)=e^{-k/d^2}s_{pk}/\sqrt k`$ at all positive $k$. The [smoothed pair and discriminant inequalities (2)](../2026-12-21/an-abel-sum-and-a-cutoff-below-the-degree.md#an-almost-constant-sum-of-positive-densities) give

~~~math
    \|v_p\|_2^2\ll dJ,\qquad
    \langle v_p,v_q\rangle\le O_{C_1}\big(d(\ln J)^2/J\big)\qquad(p\ne q)
~~~

as an upper bound on the real scalar product. Hence an average $`m^{-1}\sum_p\pm v_p`$ for arbitrary signs has squared norm $`O_{C_1}(d(\ln J)^2/J)`$ by splitting into the two signs and applying the upper bounds separately. Pair with $`1_{k<d}1_{k\in I}w_k e^{k/d^2}s_k/\sqrt k`$ and choose the signs giving the absolute values. Cauchy–Schwarz and (1) give (8).

The full signed sum at each prime is at most $-d(\ln p-(p+1)H-\ln2)$ by the same finite minorant and $`|\mathrm{Res}(P,P_p)|\ge p^d`$, since the polynomial $`P_p`$ of the powered roots equals $P$ modulo $p$. Thus if $h=o(J)$ and $`S_E(d)=o(dJ)`$, the complement of $I$ alone has negative correlation at most $-(2-o(1))d\ln J$ for all but $o(m)$ primes, by (8) and Markov's inequality. The bound does not exclude concentration on indices outside weighted short lists.
