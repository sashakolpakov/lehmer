# Removing dense fibers at one prime without a degree cutoff

## The scale of a fiber at the marked root

Let $\alpha$ be a nontorsion algebraic unit. At width $n$ consider the integer polynomials of degree less than $n$ vanishing at $\alpha$, in the Euclidean coefficient metric. Use the [first slope](the-first-slope-on-an-arbitrary-set-of-active-positions.md#the-interval-theorem)

~~~math
         t=\min_{M\ne0}\frac{\ln\det M}{\mathop{\mathrm{rank}}M},
~~~

where $M$ runs over nonzero sublattices of this kernel and $\det M$ is covolume in its span. Take the minimizer of greatest rank. Let $G$ be the primitive gcd of its rows with positive leading coefficient. We work as $t\to0$, so $G$ is monic with unit constant coefficient. For such polynomials $P$ let $d_P=\deg P$, $H_P=\ln M(P)$ for log Mahler measure and $E_P(v)$ for log volume of the first $v$ coefficient shifts less $vH_P$. Use zero for all three quantities at $P=1$. Put

~~~math
       D=d_G,\qquad L=\ln(1/t),\qquad Y=n(t-H_G)>0.
~~~

Take a prime $q\le 1/t$. All the results below also hold for an arbitrary integer $2\le q\le 1/t$. Write $f(z)$ for multiplicity in $G$, zero at nonroots. For each labeled root $(z,k)$ with $1\le k\le f(z)$ put

~~~math
       r_k(z)=\#\{w:w^q=z^q,\ f(w)\ge k\},
                \qquad r=r_{f(\alpha)}(\alpha).
~~~

Thus $r$ counts the distinct roots in the marked fiber at the highest multiplicity level of the marked root. The sum in (2) uses all roots, including roots of unity.

**Theorem.** With absolute constants and uniformly in the stride,

~~~math
        r_1(\alpha)\ll r.                                             \tag{1}
~~~

There is an absolute $C_0$ such that for every $C\ge C_0$ we have

~~~math
 \boxed{\displaystyle
    \sum_{\substack{(z,k)\\ r_k(z)< r/C\ \mathrm{or}\ r_k(z)>Cr}}
               \big(L+n\ln^+|z|\big)
           \ \ll\ \frac{Y}{\sqrt{\ln C}}+o(Y).}                       \tag{2}
~~~

Here $\ln^+x=\max(0,\ln x)$ and the little-oh error is independent of $q,C$. For example, when the marked fiber is a singleton, all roots in fibers of cardinality tending to infinity together have degree $o(Y/L)$, counting all multiplicities. This follows from $r_1(z)$ controlling the first level and the multiplicity estimate at the end.

The proof compares the two divisors on opposite sides of a cut in the ordered multiplicities. It allows coincidences among any number of unmarked roots. The estimate by itself permits a large degree concentrated at the marked scale. It does not assume a lower bound for log measure through degree $n$.

## The two divisors at one cut

For any monic integer polynomial $P$ with unit constant coefficient, let $P_i$ put at $y$ the $`i`$th largest multiplicity in $P$ among its $q$ preimages, including zero multiplicities. The layers $P_i$, $1\le i\le q$, are monic integral with unit constant coefficient by Galois invariance. Write $P^{[q]}=\prod_i P_i$, which raises roots to the power $q$ with multiplicities added.

For $1\le j\le q$ take

~~~math
        J=G_j,\qquad A(T)=J(T^q),\qquad
        R=\gcd(G,A),\qquad B=G/R,\qquad
        e_j=\frac{j(E_J(n)+d_J)}{Y}.
~~~

The labels in $R$ are exactly the ones with $r_k(z)\ge j$, taking the first multiplicities at each root. Those with $r_k(z)<j$ give $B$. In particular $\alpha$ occurs in $B$ if and only if $r<j$, and it occurs in $R$ if and only if $r_1(\alpha)\ge j$.

We will prove that for $e_j$ sufficiently small,

~~~math
        E_G(n)\ge E_B(n)+E_R(n)-O\big(Y(\sqrt{e_j}+1/L)\big),       \tag{3}
~~~

~~~math
        E_U(n)+L d_U+nH_U\ll Y\sqrt{e_j}+o(Y).                        \tag{4}
~~~

In (4), $U$ can be either of $B,R$ whose **complementary divisor** vanishes at $\alpha$. In particular the marked root cannot lie on both sides of such a cut once the absolute bound on $e_j$ is sufficiently small and $t$ is sufficiently small.

### Width bounds

By the first-slope theorem and its [codimension estimate](the-first-slope-on-an-arbitrary-set-of-active-positions.md#shifting-the-minimizing-lattice),

~~~math
           E_G(n)=(1+o(1))Y,\qquad D L\ll Y\le nt .
~~~

For any divisor $P$ of $G$,

~~~math
                           E_P(n)\gg d_P L .                           \tag{5}
~~~

Indeed take $\lfloor t^{-1/2}\rfloor$ disjoint blocks of $d_P$ consecutive powers modulo $P$. They fit in width $n$ and each block forms an integral basis. The [disjoint block bound](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives log kernel covolume at least $(d_P/2)\ln\lfloor t^{-1/2}\rfloor$ at the combined width. The linear term there is at most $d_P\sqrt t$ since $H_P\le t$. Monotonicity in the shift count gives (5).

Use the [comparison of widths (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) in the form

~~~math
 E_P(b)-E_P(a)
       \ll d_P+\frac{1+\ln(b/a)}{\ln(a/d_P)}(E_P(a)+d_P)
                      \qquad (b\ge a\gg d_P)
~~~

when the ratio $a/d_P$ is sufficiently large. The constant polynomial requires no comparison. For $P\mid G$, this gives $E_P(2qn)\ll E_P(n)+d_P$ since $\ln q\le L$ and $\ln(n/D)\ge L-O(1)$. Also

~~~math
             E_P(n)-E_P(\lfloor n/2\rfloor)\ll E_P(n)/L
~~~

by (5). By [interleaving the powered layers (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $2n$,

~~~math
 \begin{aligned}
    \sum_{i=1}^q(E_{P_i}(n)+d_{P_i})
            &\le E_P(2qn)+d_P qH_P+d_P\ll E_P(n)+d_P .
 \end{aligned}                                                        \tag{6}
~~~

Here $qH_P\le1$ and $\sum_i d_{P_i}=d_P$. In particular $\sum_j e_j/j\ll1$ by taking $P=G$. No bound on how many powers coincide was used.

## The interaction across the cut

Use normalized circle measure in turns, $V(x)=-\ln|2\sin(\pi x)|$, the pairing $`\mathcal B(\rho,\mu)=\int(V*\mu)\,d\rho`$, and the energy $\mathcal E(\rho)=\mathcal B(\rho,\rho)$. For a monic polynomial $P$ let $\mu_P$ sum the Poisson probabilities of its roots at their arguments with radii $\exp(-|\ln|z||)$, allowing point masses for boundary roots. Then $`V*\mu_P=H_P-\ln|P(e^{2\pi i x})|`$.

We use the [variational formula (2) and folded resultant estimate](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials). At a shift count $v$ large enough compared with $d_P$, there is an optimizer $\nu_P$ satisfying

~~~math
 \begin{aligned}
  E_P(v)\ \le\ \mathcal L_P(v)
      &=\max_{0\le \nu\le v+d_P,\ \int\nu=d_P}
                  \left(\mathcal B(\nu,\mu_P)-\tfrac12\mathcal E(\nu)\right)
                       \le E_P(v)+d_P/2 ,
   \\ V*(\mu_P-\nu_P)&=h_P-\delta_P,\qquad
       h_P\ge0,\quad \int h_P=\delta_P,\qquad
   \mathcal L_P(v)=v\delta_P+\tfrac12\mathcal E(\nu_P).
 \end{aligned}                                                        \tag{7}
~~~

Use zero densities for the constant polynomial. In particular for any bounded nonnegative density $\rho$ of mass $d$, Fourier Cauchy–Schwarz gives

~~~math
 \begin{aligned}
 -\sqrt{2\mathcal E(\rho)\mathcal L_P(v)}-d\delta_P
       &\le\mathcal B(\rho,\mu_P)
       \\ &\le\sqrt{2\mathcal E(\rho)\mathcal L_P(v)}
                                      +\|\rho\|_\infty\delta_P .
 \end{aligned}                                                        \tag{8}
~~~

Let $\nu$ be the optimizer for $B$ at $v=\lfloor n/2\rfloor$, and put $Z=Y+E_B(n)$. Thus $\delta_B\ll Z/n$. Push $\nu$ forward by multiplication by $q$ to form $\rho$. It has mass $d_B$ and density bounded by $v+d_B$ by averaging on the preimages. We claim that

~~~math
                         \mathcal E(\rho)\ll j Z .                     \tag{9}
~~~

The identity $\sum_{a=0}^{q-1}V((x+a)/q)=V(x)$ and (7) give $`V*\rho\le V*\mu_{B^{[q]}}+q\delta_B`$. Here pushing forward each Poisson probability raises the corresponding root to the power $q$. Thus

~~~math
          \mathcal E(\rho)\le \sum_{i\lt j}\mathcal B(\rho,\mu_{B_i})
                                               +d_B q\delta_B .
~~~

Indeed in each fiber strictly fewer than $j$ preimages have multiplicity larger than the $`j`$th largest multiplicity in $G$, so $B_i=1$ for $i\ge j$. At width $n$, (6) applied to $B$ gives $\sum_i\mathcal L_{B_i}(n)\ll Z$. Summing the upper bound in (8) and using Cauchy–Schwarz bounds the right side by

~~~math
                O\big(\sqrt{j Z\mathcal E(\rho)}+ Z + d_B qZ/n\big).
~~~

Since $qD/n\ll 1/L$, this proves (9).

The substitution defining $A$ gives
$\mathcal B(\nu,\mu_A)=\mathcal B(\rho,\mu_J)$. Apply the lower bound in (8) with $P=J$ at width $n$. By (9) and $\mathcal L_J(n)\le e_jY/j$,

~~~math
            \mathcal B(\nu,\mu_A)
                  \ge -O\big(\sqrt{e_j ZY}+d_B e_jY/(jn)\big).
~~~

Now $A/R$ and $B$ are coprime. By the folded resultant estimate with the optimizer for $B$,

~~~math
    \mathcal B(\nu,\mu_{A/R})
      \le d_B H_{A/R}+d_{A/R}(H_B+\delta_B)
      \le D q t+qD(t+O(Z/n))\ll Z/L .
~~~

The second inequality uses $H_A=H_J\le q H_G$ and $d_A=q d_J\le qD$. Subtracting gives, for $e_j\le1$,

~~~math
           \mathcal B(\nu,\mu_R)\ge -O\big(Z(\sqrt{e_j}+1/L)\big).     \tag{10}
~~~

## Using the first slope

Let $\eta$ optimize (7) for $R$ at $n-v$. The masses and caps of $\nu,\eta$ add to those for $G$ at $n$. Testing with $\nu+\eta$ gives

~~~math
 \begin{aligned}
 E_G(n)+D/2
    &\ge E_B(v)+E_R(n-v)
       +\mathcal B(\nu,\mu_R)+\mathcal B(\eta,\mu_B-\nu)
    \\ &\ge E_B(v)+E_R(n-v)
       -O\big(Z(\sqrt{e_j}+1/L)\big)-d_R\delta_B .
 \end{aligned}
~~~

Here the last pairing uses $`V*(\mu_B-\nu)\ge-\delta_B`$. Since $d_R\delta_B\ll Z/L$, the width bound after (5) yields

~~~math
    (1-O(1/L))(E_B(n)+E_R(n))
          \le E_G(n)+O\big((Y+E_B(n))(\sqrt{e_j}+1/L)\big).
~~~

Choose the upper bound on $e_j$ sufficiently small and $t$ sufficiently small. Absorption first gives $E_B(n)+E_R(n)\ll Y$, then substitution proves (3).

Write $G=PU$ where $P$ is one of $B,R$ vanishing at $\alpha$. Its fitting shifts at width $n$ are relations, so

~~~math
              E_P(n)\ge E_P(n-d_P)\ge(n-d_P)(t-H_P)
                           \ge Y+n H_U-D t .
~~~

Combine this with (3), $E_G(n)=Y+o(Y)$ and (5) for $U$ to obtain (4). If both divisors vanished, each would have excess at least $Y-o(Y)$, contradicting (3) for sufficiently small $e_j$. This also shows why the use of the actual minimizing lattice matters.

## Choosing the level by harmonic averaging

By (6), in every integer interval $I\subseteq[1,q]$ there is a $j$ with

~~~math
                  e_j\ll\left(\sum_{i\in I}\frac1i\right)^{-1}.      \tag{11}
~~~

If $r_1(\alpha)/r$ exceeds a sufficiently large absolute constant, use $I=(r,r_1(\alpha)]$. We would obtain a cut with $e_j$ sufficiently small where both $R$ and $B$ vanish at the marked root. This proves (1).

For the upper tail of (2), when $Cr<q$ use $I=(r,Cr]$. Its harmonic sum is at least a constant times $\ln C$. For sufficiently large $C$ this gives an admissible cut with $e_j\ll1/\ln C$. The divisor $B$ contains $\alpha$, and every label with $r_k(z)>Cr$ is in $R$. The sum of $L+n\ln^+|z|$ over all labels in $R$ is $Ld_R+nH_R$, so (4) gives the required estimate. When $Cr\ge q$ this tail is empty.

For the lower tail, when $r/C>1$ use $I=[r/C,r]$, which again has harmonic sum at least a constant times $\ln C$. Now $R$ contains $\alpha$, and all labels with $r_k(z)<r/C$ are in $B$. Apply (4) to $B$. When $r/C\le1$ the lower tail is empty.

Finally the [quadratic multiplicity bound (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) at width $\lfloor D/\sqrt t\rfloor$ gives $\sum_z f(z)^2\ll Y/L$. Indeed this width lies below $n$ and its log volume is at most $E_G(n)+D\sqrt t=O(Y)$. The first level of (2) gives the number of distinct roots with $r_1(z)>Cr$ at most $O(Y/(L\sqrt{\ln C}))+o(Y/L)$. By Cauchy–Schwarz,

~~~math
               \sum_{z:\ r_1(z)>Cr} f(z)
                    \ll \frac{Y}{L(\ln C)^{1/4}}+o(Y/L).
~~~

This proves the assertion counting all multiplicities for a singleton marked fiber. The calculation controls the two tails for each stride separately. It leaves open whether the roots at the marked scale can account for a degree comparable to $Y/L$ at many strides simultaneously.
