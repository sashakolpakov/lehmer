# One near-minimum with all root degrees and a moving cutoff

The [power-orbit construction](the-longest-run-of-failed-zero-sums-on-a-power-orbit.md#the-finite-problem-with-a-longer-search) starts at one fixed stride and a fixed unit. We let the stride grow up to the limit set by the **minimum binary count at the prime bit length**. All root degrees through a much larger bound occur together, including the even ones. One prime gives the whole array, with at most one ambiguous column in its divisibility test.

## An array in a single cyclic group

For $n=2^j$ write $`S_*`$ for the minimum log number of binary sums on $1,y,\ldots,y^{n-1}$ over all odd primes $p$ of bit length $n$ and all $y$ of order at least $n$. At any one prime let $S_n(z)$ be the analogous log count for a multiplier $z$. Write $S_n^{(M)}$ for the log count with digits from zero through $M$, and define

~~~math
          T_q(z)=\left\{\sum_{a=0}^{n-1} b_{qa}z^{qa}:
               \sum_{i=0}^{qn-1} b_i z^i=0,\ b_i\in\{-1,0,1\}\right\}
                     \qquad(q\ge2).
~~~

Set

~~~math
             L=\exp\left(\frac{j}{(\ln j)^2}\right),
                    \qquad M=\lfloor e^L\rfloor .
~~~

**Theorem.** Suppose uniform exponential growth of the ordinary binary sets fails. Then on a set of indices $j$ of natural density one there is a real number $\kappa=\kappa_j$ satisfying

~~~math
         \kappa\sim n(\ln2)/S_*,\qquad \kappa\to\infty,\qquad
                              \kappa\ll j^3 .
~~~

At $2^{n-o(n)}$ primes of exactly $n$ bits there is a single $y$ of order greater than $p^{1/3}$ coprime to every integer through $L$. For each $1\le r\le L$ there is therefore a unique $x_r\in\langle y\rangle$ with $x_r^r=y$. These multipliers are distinct and $x_r^a=x_{r/a}$ for $a\mid r$.

The following estimates hold simultaneously for **every** choice of $x$ with $x^r=y$, $1\le r\le L$, and every integer $2\le q\le L$.

* Even with the larger alphabet, all the roots have almost the minimum binary count,

~~~math
                    S_*\le S_n(x)\le S_n^{(M)}(x)
                                      \le (1+o(1))S_* .                \tag{1}
~~~

* Below the cutoff there is a divisibility table,

~~~math
 \boxed{\begin{aligned}
 q\le(1-1/L)\kappa,\quad q\mid r
       &\quad\Longrightarrow\quad T_q(x)=\{0\},
 \\ q\le(1-1/L)\kappa,\quad q\nmid r
       &\quad\Longrightarrow\quad\ln |T_q(x)|\ge(2-o(1))S_* .
 \end{aligned}}                                                       \tag{2}
~~~

  In the first line the conclusion survives allowing $|b_i|\le M$. In fact for every $2\le q\le(1-1/L)\kappa$, every relation of this weight on $qn$ sites splits separately into classes modulo $r$.

* For $q>\kappa$ we have $|T_q(x)|>1$, and for each fixed $\epsilon>0$,

~~~math
          q\ge(1+\epsilon)\kappa
          \quad\Longrightarrow\quad
          \ln |T_q(x)|\ge
                 \left(\frac{\epsilon}{1+\epsilon}-o(1)\right) S_* .   \tag{3}
~~~

Thus the interval omitted between the two tests contains at most one integer. The number of simultaneously available root degrees grows faster than any fixed power of the stride cutoff. No cutoff is asserted to remain bounded.

One consequence uses only a **single witness**. For fixed $0<\delta<1$, it would suffice to prove on a positive lower density of indices $j$ with $`S_*/n`$ sufficiently small that, for every $p,y$ as above with $`S_n(y)\le(1+\delta)S_*`$, there is a $q$ with

~~~math
               2\le q\le(1-\delta)n(\ln2)/S_*,
                       \qquad |T_q(x_q)|>1 .
~~~

Here the hypotheses on $y$ are just the order and binary count conditions, and $x_q$ is its root in the subgroup. One can even allow the larger signed coefficients in this witness. This follows by taking $r=q$ in (2). The requirement is open.

## Choosing a degree below the bit length

Write $h_D$ for the minimum positive log Mahler measure of units of degree at most $D$. For $D\ge2$ it exists by coefficient finiteness. Under the failure hypothesis $h_D\to0$ by the [all-prime estimate](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and the [equivalence with uniform growth](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). The [degree bound](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length) gives $h_{2^j}\gg j^{-3}$.

Take

~~~math
           a_j=\left\lceil\frac{j}{(\ln j)^{3/2}}\right\rceil ,
       \qquad D=2^{j-a_j}.
~~~

On a set of indices of natural density one,

~~~math
           H=h_D=(1+o(1))h_n,\qquad
           D L^A=o(n)\quad\text{for every fixed }A>0 .               \tag{4}
~~~

Indeed sum $\ln(h_{2^{j-a_j}}/h_{2^j})$ over $J<j\le2J$. Each nonnegative one-step log decrease occurs at most $O(J/(\ln J)^{3/2})$ times, and their sum through $2J$ is $O(\ln J)$. Thus at most $O(J/(\ln J)^{1/4})$ indices in this interval have log ratio above $(\ln J)^{-1/4}$. Apply this to consecutive dyadic intervals of indices. The second assertion follows directly from $a_j/\ln L\to\infty$.

Choose a unit $\beta$ attaining $H$ with smallest degree $d$ at ties. Write $E=\mathbb Q(\beta)$ and set $\kappa=(\ln2)/H$. By the [root product and relative norm arguments](the-longest-run-of-failed-zero-sums-on-a-power-orbit.md#counting-distinct-values-before-excluding-primes), $X^m-\beta$ is irreducible over $E$ for every $m\ge1$, and every positive power of $\beta$ generates $E$. In particular for any $\xi^r=\beta$ and positive integer $q$,

~~~math
      [\mathbb Q(\xi^q):\mathbb Q]=\frac r{\gcd(q,r)}d,\qquad
              \ln M(\xi^q)=\frac q{\gcd(q,r)}H .                     \tag{5}
~~~

Here $M(\cdot)$ is Mahler measure. Indeed $\mathbb Q(\xi^q)$ contains $\beta^q$ and hence $E$. Bézout now gives $\mathbb Q(\xi^q)=E(\xi^{\gcd(q,r)})$, and summing the positive logarithms over embeddings gives the measure formula.

## Controlling the cyclotomic intersection of every radical field

Let $C$ be the union of the cyclotomic fields. Put $w=|\mu(E)|$, the number of roots of unity in $E$. For each $m$ let $F_m=E(\beta^{1/m})$ with any choice of root. We claim

~~~math
        F_m\cap C\ \subseteq\ B_0=F_w\cap C,\qquad
                         [B_0:\mathbb Q]\le j^{O(1)} .                 \tag{6}
~~~

For the first assertion put $U=EC$ and choose $\xi^m=\beta$ giving $F_m$. The extension $U(\xi)/U$ is Galois and acts by a subgroup of the $`m`$th roots of unity on $\xi$. Let its degree be $m/a$. Then $\alpha=\xi^{m/a}$ lies in $U$ and $\alpha^a=\beta$. By irreducibility $[E(\alpha):E]=a$. It follows that $F_m\cap U=E(\alpha)$ since $[U(\xi):U]\le [F_m:F_m\cap U]$ and the right hand side is at most $m/a$.

For $a>1$ the extension $E(\alpha)/E$ is abelian as a subextension of $U/E$. It contains a primitive $`a`$th root of unity $\zeta$ and has an automorphism $\tau$ with $\tau\alpha=\zeta\alpha$ by normality and irreducibility. Write $\sigma\alpha=\zeta^{c_\sigma}\alpha$ and $\sigma\zeta=\zeta^{\chi_\sigma}$ for each automorphism. Commutativity gives

~~~math
             (\chi_\tau-1)c_\sigma\equiv \chi_\sigma-1\bmod a .
~~~

If $0<b<a$ represents $\chi_\tau-1$, then $\alpha^b/\zeta$ belongs to $E$ and its $`a`$th power is $\beta^b$. This is a nontorsion unit of degree at most $d$ and log measure at most $(b/a)H$, a contradiction. Hence $\chi_\tau=1\bmod a$, so every $\chi_\sigma=1\bmod a$. Thus $a\mid w$, and $E(\alpha)\subseteq F_w$ since all $`a`$th roots of unity belong to $E$. This inclusion also holds for $a=1$.

By the [abelian subfield estimate (1)](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate), $[E\cap C:\mathbb Q]\ll(\ln(2d))^3\ll j^3$. This applies also as a bound on $\varphi(w)$, so $w\ll j^6$ by $\varphi(w)\ge\sqrt{w/2}$. Finally $[B_0:E\cap C]=[EB_0:E]\le w$ by the compositum formula for the abelian field $B_0$. This proves (6).

## Prescribing the small prime factors of the reduction order

We want $y$ to have order coprime to all primes through $L$. A direct extension by a root of degree $`\mathop{\mathrm{lcm}}(1,\ldots,\lfloor L\rfloor)`$ can have excessive degree. We first choose the cyclotomic action, then adjoin a root of just the part of $p-1$ supported on those primes.

Choose a Haar uniform element $u$ of $`\mathop{\mathrm{Gal}}(C/B_0)`$, viewed in $`\widehat{\mathbb Z}^{\,\times}`$ via the action on roots of unity. For primes $\ell\le L$ set

~~~math
       b_\ell=[B_0\cap\mathbb Q(\mu_{\ell^\infty}):\mathbb Q],
       \qquad v_\ell=v_\ell(u-1).
~~~

The product of these degrees is at most $[B_0:\mathbb Q]$ by linear disjointness of cyclotomic fields of relatively prime conductors. The image on $\mu_{\ell^i}$ has index at most $b_\ell$ in the full group of units, so

~~~math
        \Pr(v_\ell\ge i)\le\min(1,b_\ell/\varphi(\ell^i)).
~~~

In particular all these valuations are finite almost surely. If $b_\ell=1$ their mean is $O(1/\ell)$. If $b_\ell>1$, their mean times $\ln\ell$ is $O(\ln b_\ell)$ uniformly. Indeed for $\ell\le 2b_\ell$ sum the trivial bound through $\lceil\log_\ell(2b_\ell)\rceil$ and a geometric tail after that. For $\ell>2b_\ell$ use $O(b_\ell\ln\ell/\ell)=O(\ln b_\ell)$ directly. Consequently

~~~math
    \mathbb E\sum_{\ell\le L} v_\ell\ln\ell
      \ll\sum_{\ell\le L}\frac{\ln\ell}{\ell}+\ln[B_0:\mathbb Q]
      \ll \ln L .
~~~

The sums here run over primes. The last estimate follows from the elementary Chebyshev bound by dyadic summation. Fix one $u$ attaining at most this bound and put

~~~math
           m=\prod_{\ell\le L}\ell^{v_\ell},\qquad
           B=m\prod_{\ell\le L}\ell,\qquad F=F_m .
~~~

Thus $m\le L^{O(1)}$ and $\ln B\ll L$. By (6), $u$ fixes $F\cap C$ and induces an element $g$ of the abelian Galois group of $V=F(\mu_B)$ over $F$. For a degree-one prime ideal of $F$ with this Frobenius at a rational prime $p\nmid B$, one has $p\equiv u\bmod B$. Hence the part of $p-1$ supported on primes at most $L$ equals $m$ exactly. The reduction $y$ of $\beta$ is an $`m`$th power, so its order divides $(p-1)/m$ as desired.

## The prime count with changing field and modulus

Write $f=[F:\mathbb Q]=md$ and let $\Delta_F$ be the absolute field discriminant. Hadamard on the power basis of $\beta^{1/m}$ and (5) give $\ln\Delta_F\le f\ln f+2fH$. Denote the maximum norm of the finite conductors of the characters of $`\mathop{\mathrm{Gal}}(V/F)`$ by $\mathcal Q$. Then

~~~math
       \mathcal Q\le B^f,\qquad
              \ln(\Delta_F\mathcal Q f^f)
                    \ll f(\ln(2f)+\ln B)=o(n).                      \tag{7}
~~~

Indeed the cyclotomic Artin map away from $B$ acts by the ideal norm modulo $B$. It is trivial on principal ideals generated by totally positive elements congruent to one modulo $B\mathcal O_F$, so the finite conductors divide $B\mathcal O_F$. Now use (4). This bound uses $f$, the degree of the base field. The degree of $V$ can be much larger.

Apply [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3) to $V/F$, with the whole Galois group as the abelian subgroup and the conjugacy class $`\{g\}`$. At $X=2^n$ and $X/2$ the counts of prime ideals of $F$ with Frobenius $g$ up to $z$ are

~~~math
      \frac{1+o(1)}{[V:F]}
        \left(\mathop{\mathrm{Li}}(z)-\theta\mathop{\mathrm{Li}}(z^\sigma)\right)
                     \quad(z=X,\ X/2),                                \tag{8}
~~~

where the second term is absent or $\theta=\pm1$ and $\sigma$ is the possible exceptional zero. The relative errors tend to zero by (7), since both $\ln X/\ln(\Delta_F\mathcal Q f^f)$ and $\ln X/f$ tend to infinity.

The exceptional term still permits a count of size $2^{n-o(n)}$. In the notation $Q_0=\Delta_F\mathcal Q f^f$, [Thorner and Zaman, Theorem 3.3](https://arxiv.org/pdf/1803.02823#page=12) gives $(1-\sigma)\ln Q_0\gg Q_0^{-2}$ for the possible real zero of the real Hecke character of $V/F$. Hence $1-\sigma\ge \exp(-o(n))$ by (7).

In the subtractive case put $v=1-X^{\sigma-1}$. Then $v\ge\exp(-o(n))$. The bracket in (8) at $X$ is $O(vX/\ln X)$ by integrating from $X^\sigma$ to $X$ since $\sigma\ge1/2$. Its increase on the dyad is $\gg vX/\ln X$ by integration of $(1-z^{\sigma-1})/\ln z$, since $1-z^{\sigma-1}\ge1-\sqrt{1-v}\ge v/2$ there. Without subtraction these bounds hold with $v=1$. Thus the relative errors in (8) stay negligible when taking differences. Also $[V:F]\le B=\exp(o(n))$.

There are at most $O(f\sqrt X)$ higher residue degree prime ideals in this range, and at most $f$ ideals above each rational prime. This yields $2^{n-o(n)}$ distinct rational primes of $n$ bits. We may discard the primes where a reduction of $\beta$ has order at most $X^{1/3}$. Each divides a nonzero norm of $\beta^i-1$ with $1\le i\le X^{1/3}$, and the sum of the log absolute norms is $O(d X^{1/3}+H X^{2/3})$. The same count of rational primes therefore remains. This proves the claimed order conditions. Two distinct indices $r,s\le L$ cannot have a common root of $x^r=x^s=y$, since its order would divide $|r-s|$ and be at least the order of $y$.

## Preserving all the small relations

Fix one of these primes and the chosen reduction from $E$. For every $x^r=y$, $1\le r\le L$, it extends by $\xi\mapsto x$ on $\mathcal O_E[\xi]$ where $\xi^r=\beta$, by monic irreducibility. If a polynomial $P$ of degree below $qn$ with integer coefficients bounded by $2M$ has $P(\xi)\ne0$, then

~~~math
       \ln |N_{\mathbb Q(\xi)/\mathbb Q} P(\xi)|
                     \le qnH+rd\ln(2Mqn).                             \tag{9}
~~~

Uniformly for $1\le q\le L$, the second term is $o(n/L)$ by (4). When $q\le(1-1/L)\kappa$ the whole right side is less than $(n-1)\ln2<\ln p$. Therefore every relation under consideration at $x$ holds at $\xi$. Independence of $1,\xi,\ldots,\xi^{r-1}$ over $E$ forces the parts in each residue class modulo $r$ to vanish separately. Reducing back proves the splitting and the divisor assertion in (2).

For (1), the embedding boxes of side $1/3$ in real and imaginary coordinates give

~~~math
       S_n^{(M)}(x)\le nH+rd\ln(CMn)=nH+o(n/L).
~~~

Indeed two distinct integral values at $\xi$ differ by at least one in some embedding by the integer norm, and the values have modulus at most $Mn\max(1,|\sigma\xi|)^n$ in each embedding $\sigma$. On the other hand $`S_*\ge n h_n`$ eventually by the all-prime estimate, using $h_n\to0$. This proves $`S_*\sim nH`$, (1), and the claimed asymptotic for $\kappa$. Also $S_n(x)\ge nH$ by (9) at $q=1$ and the [binary lower bound at a small-measure unit](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums).

## Nondivisors give many distinct partial sums

Take $2\le q\le(1-1/L)\kappa$ and $q\nmid r$. Write $g=\gcd(q,r)$ and $b=q/g\ge2$. We prove the more precise estimate

~~~math
            \ln |T_q(x)|\ge
               \begin{cases}
                  (1-o(1)) b S_* ,& b\le 4,
                  \\ (1/2-o(1)) b S_* ,& b>4 .
               \end{cases}                                           \tag{10}
~~~

In each of the $r/g$ classes $0\le c<r$ divisible by $g$, choose $0\le l_c<b$ with $q\mid c+rl_c$. For $v=\lfloor gn/r\rfloor-1$ use the two lists of positions

~~~math
              c+r(l_c+bi),\qquad c+r(l_c+1+bi),\qquad 0\le i\lt v .
~~~

They fit below $qn$ since $r-1+rbv<qn$. Only the first list lies in the multiples of $q$. Up to a common factor the corresponding binary sets at $\xi$ are $U$ and $\beta U$, where $U$ uses $v$ powers of $\beta^b$.

By (5), $\ln M(\beta^b)=bH\le\ln2$. The [triangular Gaussian lower bound and concavity estimate](the-rank-of-the-residue-classes-in-one-signed-zero-sum.md#what-a-failure-forces-at-all-shorter-powers) give $\ln |U|\ge(3/4)vbH$. If $b\le4$ we have $bH\to0$ and the binary lower bound gives $\ln |U|\ge vbH$. Embedding boxes give

~~~math
                  \ln |U+\beta U|\le vbH+d\ln(Cv).
~~~

Indeed $|\sigma\beta|\le e^H<2$ for all embeddings. The error is $o(vbH)$ uniformly by (4) since $v\gg n/L$ and $H\gg j^{-3}$. In a largest fiber of $(u_1,u_2)\mapsto u_1+\beta u_2$ on $U^2$ all first coordinates are different. Its log size is at least $2\ln|U|-\ln|U+\beta U|$. Subtract a fixed pair of binary representatives from the representatives of the pairs in this fiber. This gives signed zero sums whose first-coordinate values have the same log count as the fiber.

Choose the pairs independently over the $r/g$ classes. The partial sums on multiples of $q$ remain distinct after combining the classes by independence over $E$, then after reduction by (9) applied to the differences of signed words. Since $(r/g)v=(1-o(1))n$, this gives (10) and hence (2).

## Passing above the cutoff

For all $2\le q\le L$, the [successive exposure of the classes](simultaneous-failure-of-the-one-class-test-at-a-single-multiplier.md#keeping-track-of-possible-nonzero-values) gives

~~~math
               (q-1)\ln |T_q(x)|\ge q S_n(x^q)-\ln p .              \tag{11}
~~~

Since $y$ has order coprime to $q$, the order of $x^q$ is at least that of $y$, so $`S_n(x^q)\ge S_*`$. This already proves (3) for $q\ge(1+\epsilon)\kappa$.

To obtain strict positivity for $\kappa<q\le2\kappa$, we show $S_n(x^q)\ge nH$. As above put $b=q/\gcd(q,r)$. When $b\le 10$, (5) and the norm bound $nbH+rd\ln n<\ln p$ at $\xi^q$ give $S_n(x^q)\ge nbH$ for large $j$ by the small-measure binary estimate. If $b>10$, restrict to $m_0=\lfloor n/4\rfloor$ powers. Here $bH\le2\ln2$, so the norm bound $m_0 bH+rd\ln n<\ln p$ still applies. The same triangular Gaussian estimate, with its increasing function $I$ satisfying $I(h)\ge 3h/4$ through $\ln2$, gives

~~~math
       S_n(x^q)\ge m_0 I(bH)
              \ge \tfrac34 m_0\min(bH,\ln2)\ge nH
~~~

for large $j$. Hence the right hand side of (11) is at least $qnH-\ln p>0$. This completes the proof.

The argument gives nearly minimal counts simultaneously at all the indicated roots if the gap vanishes. A uniform positive lower bound, or a proof that even one of the required signed relations mixes the classes below the moving cutoff, remains open.
