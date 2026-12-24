# Binary min-entropy modulo small ideals and the Frobenius congruences

Let $\alpha$ be a nontorsion algebraic unit with monic minimal polynomial $R$ of degree $d$. Assume $\alpha$ is reduced, meaning that no quotient of distinct conjugates is a root of unity. Put $O=\mathbb Z[\alpha]$, $J=\ln d$ and $H=\ln M(R)$. Take independent fair bits $`b_j`$ and put

~~~math
                 B(X)=\sum_{j=0}^{n-1} b_j X^j .
~~~

**Theorem.** Fix $C>0$. As $d\to\infty$, uniformly over $H\le1$, $n\ge 3dJ^6$ and all ideals $I\subseteq O$ with $Q=[O:I]$ finite and $\ln Q\le C dJ$,

~~~math
       \boxed{\displaystyle
         -\ln\max_{y\in O/I}\Pr(B(\alpha)\equiv y\bmod I)
                         =\ln Q-o(dJ).}                               \tag{1}
~~~

If $H\le J^{-\epsilon}$ with $0\lt\epsilon\le1$, the error in (1) is $`O_C(dJ^{1-\epsilon}\ln J)`$. For $H\le 2^{-13}(\ln J)/J$, [bound (12)](#a-sharper-error-for-smaller-measures) gives $`O_C(d\sqrt{JH\ln J})`$ **without the reducedness hypothesis**. The Shannon entropy in nats satisfies the same error bounds. These are additive errors, which need not be small compared with $\ln Q$ when the index is much smaller.

## Frobenius and the shared information

Let $\beta$ be a reduced nontorsion algebraic unit of degree $d$ with minimal polynomial $P$, and let $`P_p`$ denote the monic polynomial on the $`p`$th powers of its conjugates for a prime $p$. Assume $p\ln M(P)\le1$. For $m\ge1$ with $m\ln p\le C J$ define

~~~math
          X_m=B\bmod P^m,\quad Y_p=B\bmod P_p,\quad
          Z_{p,m}=Y_p\bmod p^m .
~~~

Remainders are taken by monic division, and the last reduction is coefficientwise. Since $`P_p\equiv P\bmod p`$ by Frobenius, $P^m$ vanishes in $`\mathbb Z[T]/(P_p,p^m)`$. Thus $`Z_{p,m}`$ is a function of each of $`X_m`$ and $`Y_p`$. Equivalently one may record $`X_m`$ by giving the first $m$ coefficients of $B(\beta+U)$ in $U$ since the conjugates are distinct. For $n\ge 3dJ^6$ we obtain

~~~math
 \boxed{\displaystyle
       \mathcal I(X_m;Y_p)\ge\mathcal H(Z_{p,m})
                       =d m\ln p-o(dJ),}                             \tag{2}
~~~

with the quantitative errors of (1) and (12) at $H=p\ln M(P)$. Here $\mathcal I$ and $\mathcal H$ denote mutual information and entropy. Indeed $\alpha=\beta^p$ is still reduced of degree $d$, has log measure $p\ln M(P)$, and $`Z_{p,m}`$ is the reading modulo $p^m O$ of index $p^{md}$. The first inequality follows by data processing. The bound holds for each prime simultaneously. Summing its right hand side over primes as a lower bound on the information in $`X_m`$ alone would require control of the dependence among the $`Z_{p,m}`$.

In the range of (12) we can replace reducedness of $\beta$ by $\mathbb Q(\beta^p)=\mathbb Q(\beta)$. This equality suffices for $`P_p`$ to be the minimal polynomial of $\beta^p$ with degree $d$ and log measure $p\ln M(P)$. The proof of (12) allows $\beta^p$ to have distinct conjugates whose quotient is a root of unity.

For instance if $\ln M(P)\sim9/(4Z^3)$ with $Z=J/\ln J$, $p\asymp Z^2\ln Z$ and $m\sim aZ$ for a fixed $a>0$, this gives at least $(2a-o(1))dJ$ nats of shared information per prime.

## A short block and its lattice

Take

~~~math
      N=\lceil dJ^5\rceil,\qquad u=\tfrac18\ln J,\qquad K=\lfloor J\rfloor .
~~~

Write $`V_w=\mathbb Z[T]_{\lt w}`$ with the Euclidean coefficient metric and let $`\Lambda_w`$ be the kernel of evaluation at $\alpha$ modulo $I$ on $`V_w`$. For $w\ge d$ the evaluation is onto and $`\det\Lambda_w=Q`$. Put

~~~math
       C_w=\min_{M\subseteq\Lambda_w}
         \big((w-\mathop{\mathrm{rank}}M)u+\ln\det M\big)
                   \le\ln Q,                                         \tag{3}
~~~

using covolumes in the spans, with $\det 0=1$. We will show that at some $w\in[N,2N]$,

~~~math
                          C_w\ge\ln Q-o(dJ).                          \tag{4}
~~~

We first explain why this suffices. Since $Kw\le n$ for large $d$, take $K$ consecutive blocks of length $w$, dropping any remaining bits by conditioning on them. For the character group of $O/I$ the map

~~~math
         \chi\longmapsto(\theta_j)_{0\le j\lt w},\qquad
         \chi(\alpha^j)=e^{2\pi i\theta_j}
~~~

identifies the characters with $`\Lambda_w^*/\mathbb Z^w`$ by surjectivity. A shift of the block permutes the characters since $\alpha$ is a unit of $O$. Fourier inversion, absolute values and Hölder with $K$ equal exponents bound the largest atom by

~~~math
       \frac1Q\sum_{\chi}\prod_{j\lt w}|\cos(\pi\theta_j)|^K
          \le \frac1Q\Theta_{\Lambda_w^*}(t),\qquad
       t=\frac1{\pi\sqrt K},\qquad
       \Theta_L(t)=\sum_{z\in L}\exp(-\|z\|^2/(2t^2)).
~~~

Indeed center the $`\theta_j`$ in $[-1/2,1/2)$ and use $`|\cos(\pi x)|\le e^{-\pi^2 x^2/2}`$ there.

For any primitive rank-$`r`$ sublattice $`D\subseteq\Lambda_w^*`$ the orthogonal complement in $`\Lambda_w`$ has determinant $Q\det D$. This follows by projecting $`\Lambda_w`$ onto the span of $D$, where its image is dual to $D$ since a basis of $D$ extends to a basis of $`\Lambda_w^*`$. By (3),

~~~math
                 \ln\det D\ge-ur-(\ln Q-C_w).
~~~

Use the [increasing log slopes](ideal-lattices-and-the-first-split-at-the-smallest-measures.md#an-exterior-norm-bound-on-all-slope-gaps) $`s_i`$ of $`\Lambda_w^*`$ with block ranks $`r_i`$. Applying this bound to the initial segment with slopes below $-u$ gives $`\sum_i r_i(-u-s_i)_+\le\ln Q-C_w`$. The [Gaussian estimates (2)–(3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) now give

~~~math
          \ln\Theta_{\Lambda_w^*}(t)
             \le\ln Q-C_w-w\ln(1-e^{-c/(t^2e^{2u})})
             =\ln Q-C_w+o(dJ)                                       \tag{5}
~~~

for an absolute $c>0$. In fact bound the sum by the product over the blocks and normalize each block to determinant one. It then has every sublattice determinant at least one. Compare the resulting width $`te^{-s_i}`$ with $te^u$ by monotonicity for smaller widths and Poisson summation for larger widths, paying at most $`r_i(-u-s_i)_+`$ in log cost. Apply the cited estimate at $te^u$ and use $K e^{-2u}\asymp J^{3/4}$. This proves (5). Together with (4) and the trivial lower bound $1/Q$ on the largest atom it proves (1).

## Why the only competing factor is cyclotomic

Apply the [span selection (4)](../2026-12-18/how-much-one-more-reading-can-reveal-at-every-prime.md#selecting-the-span) to the preimage of $I$ in $\mathbb Z[T]$. This ideal allows cancellation of $T$ since $\alpha$ is a unit. At some $w\in[N,2N]$ a greatest-rank minimizer in (3) is

~~~math
                M=\Lambda_w\cap G V_{w-g},
           \qquad g=\deg G,\qquad G(0)\ne0,
~~~

where $G$ is primitive with positive leading coefficient. The zero minimizer is impossible since $Nu>\ln Q$. Write $`H_F=\ln M(F)`$ for log Mahler measure of a polynomial $F$ and $`E_F(b)`$ for the log covolume of its first $b$ coefficient shifts minus $`bH_F`$. This excess is nonnegative and nondecreasing since each new orthogonalized length is at least $`e^{H_F}`$ by Jensen and Parseval. We have

~~~math
       C_w=gu+(w-g)H_G+E_G(w-g)+\ln[G V_{w-g}:M].
~~~

Thus $`g\ll_C dJ/u`$, $w-g\ge d$ and $`H_G\ll_C J^{-4}`$. The leading and constant coefficients of $G$ are units because their absolute values are at most $`e^{H_G}`$. A nontorsion factor would cost $\gg (\ln J/J)^3$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md), using degree at most $2N$, with bounded degrees handled by finiteness at bounded measure. Hence $G$ is cyclotomic, with repetitions allowed.

Evaluation of $`G V_{w-g}`$ modulo $I$ gives $(G(\alpha)O+I)/I$. Its size is at least $`Q/|\mathop{\mathrm{Res}}(R,G)|`$ by the norm of $G(\alpha)$. Consequently, with $`V=gu+E_G(w-g)`$,

~~~math
          0\le\ln Q-C_w\le \ln|\mathop{\mathrm{Res}}(R,G)|-V.         \tag{6}
~~~

For $G=1$ this proves (4). Otherwise we bound the last difference, retaining the cost $V$ in the estimate.

## The resultant against a cyclotomic factor

Set

~~~math
        L=\min\{J,\sqrt u/H\},\qquad v=\lfloor N/(8L)\rfloor .
~~~

Then $L\to\infty$ uniformly, $LH\le\sqrt u$ and $v\gg dJ^4$. We will show

~~~math
       \ln|\mathop{\mathrm{Res}}(R,G)|
          \le o(V)+O\left(\sqrt{dJ V\,\frac{\ln L}{L}}\right).         \tag{7}
~~~

All estimates below are uniform with $C$ fixed. We recall the [circle estimates (4), (6)–(8)](joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities). On the circle in turns let $`W(x)=-\ln|2\sin\pi x|`$, $`\mathcal B(f,h)=\int (W*f)\,dh`$ and $`\|f\|^2=\mathcal B(f,f)`$. This last expression is a squared seminorm on bounded real densities by Fourier expansion. For a monic unit polynomial $F$ of degree $`d_F`$, let $`\mu_F`$ be the sum over roots $z$ of the Poisson probability measures at their angles of radii $`e^{-|\ln|z||}`$, including point masses for radius one. At width $v$ with $`v/d_F`$ sufficiently large there is a density $`\nu_F`$ of mass $`d_F`$, bounded between zero and $`v+d_F`$, and $`\delta_F\ge0`$ such that

~~~math
 \begin{aligned}
   \mathcal L_F(v)
      &=\max_{0\le f\le v+d_F,\ \int f=d_F}
                \left(\mathcal B(\mu_F,f)-\tfrac12\|f\|^2\right)
        =v\delta_F+\tfrac12\|\nu_F\|^2\le E_F(v)+d_F/2,
   \\ W*(\mu_F-\nu_F)&\ge-\delta_F .
 \end{aligned}                                                        \tag{8}
~~~

Use zero data for $F=1$. For coprime monic integral unit polynomials,

~~~math
   \mathcal B(\mu_F,\mu_D)
        \le d_D H_F+d_F H_D-\ln|\mathop{\mathrm{Res}}(F,D)| .          \tag{9}
~~~

For squarefree $F$ the Vandermonde estimate gives $`2E_F(v)\le d_F\ln(v+d_F)`$, using its nonzero integral discriminant.

Write $`\nu=\nu_R`$. In particular $`\delta_R\ll dJ/v\ll L/J^4`$ and $`\mathcal L_G(v)\ll V`$. For primes $L\le q\le2L$ let $`\rho_q`$ be the pushforward of $\nu$ by multiplication by $q$ on the circle. Its density is the average over the preimages, with the same cap and mass as $\nu$. Pushing forward $`\mu_R`$ gives $`\mu_{R_q}`$ for the polynomial on the $`q`$th powers. Summing the potential inequality in (8) over the preimages, using the product formula for the sine, gives

~~~math
                   W*(\mu_{R_q}-\rho_q)\ge-q\delta_R .
~~~

By reducedness $`R_q`$ is irreducible of degree $d$ with $`H_{R_q}=qH`$. Testing (8) with $`\rho_q`$ therefore gives $`\|\rho_q\|^2\le 2\mathcal L_{R_q}(v)+2dq\delta_R\ll dJ`$. Distinct primes $q,r$ give coprime polynomials by the distinct log measures. Applying the potential inequalities twice and then (9) yields

~~~math
              \mathcal B(\rho_q,\rho_r)
                    \le d(q+r)(H+\delta_R)\ll d\sqrt u .
~~~

The average $\bar\rho$ over these primes consequently satisfies

~~~math
              \|\bar\rho\|^2\ll dJ\,\frac{\ln L}{L}+d\sqrt u
                       \ll dJ\,\frac{\ln L}{L},                      \tag{10}
~~~

by the prime number theorem and $L\le J$.

### Orders divisible by the averaging prime

Write $`G=\prod_l\Phi_l^{a_l}`$ in cyclotomic factors and set $`G'_q=\prod_l\Phi_l^{a_{ql}}`$. Then

~~~math
     G(T)\mid G(T^q)G'_q(T^q),\qquad
     d_{G'_q}\le g/(q-1),\qquad
     \mathcal L_{G'_q}(v)\ll V/q .                                   \tag{11}
~~~

Indeed the first factor supplies the multiplicity at orders prime to $q$, the second at orders divisible by $q$. The degree bound uses $\varphi(ql)\ge(q-1)\varphi(l)$. For the last estimate use the [powered layers (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) for $G$ at block width $2v$. In a fiber over a primitive $`l`$th root at least $q-1$ preimages have order $ql$, so the second through penultimate layers equal $`G'_q`$. All layers have zero log measure. Since $2qv\le w-g$ and $`d_{G'_q}\le v`$,

~~~math
                 (q-2)E_{G'_q}(v)\le E_G(2qv)\le V.
~~~

Now apply (8) to obtain (11).

The quotient in (11) is cyclotomic of degree $O(qg)$, hence coprime to $R$. Its pairing with $\nu$ is at most $`O(qg(H+\delta_R))`$ by (8)–(9). Using $`W*\mu_{F(T^q)}(x)=(W*\mu_F)(qx)`$ gives

~~~math
       \mathcal B(\nu,\mu_G)\ge
        \mathcal B(\rho_q,\mu_G)+\mathcal B(\rho_q,\mu_{G'_q})
                              -O(qg(H+\delta_R)).
~~~

The error is $O(g\sqrt u)=o(V)$. Replace the second arguments on the right by $`\nu_G,\nu_{G'_q}`$ via (8), losing at most $O(dV/v)=o(V)$. The second pairing after replacement has absolute value $O(\sqrt{dJ V/L})$ by (11). Average the first pairing over $q$ and apply (10) and Cauchy–Schwarz. This gives

~~~math
        \mathcal B(\nu,\mu_G)\ge
                    -o(V)-O\left(\sqrt{dJ V\,\frac{\ln L}{L}}\right).
~~~

Finally (8)–(9) imply $`\ln|\mathop{\mathrm{Res}}(R,G)|\le g(H+\delta_R)-\mathcal B(\nu,\mu_G)`$. This proves (7).

## The error term

Combining (6)–(7) and completing the square in $\sqrt V$ gives

~~~math
              0\le\ln Q-C_w\ll_C dJ\,\frac{\ln L}{L}.
~~~

The Gaussian error in (5) is smaller than this bound. Since $L\to\infty$ this proves (4) and (1). If $H\le J^{-\epsilon}$ for $`0\lt\epsilon\le1`$ then $L\ge J^\epsilon$ and the error is $`O_C(dJ^{1-\epsilon}\ln J)`$ as claimed.

### A sharper error for smaller measures

Here $\alpha$ can be **any** nontorsion algebraic unit of degree $d$. Keep $n\ge3dJ^6$ and $\ln Q\le C dJ$. For $H\le 2^{-13}(\ln J)/J$ we prove

~~~math
        \boxed{\displaystyle
               \ln Q+\ln\max_y\Pr(B(\alpha)\equiv y\bmod I)
                        \ll_C d\sqrt{JH\ln J}.}                      \tag{12}
~~~

In particular this is $o(d)$ whenever $H=o(1/(J\ln J))$. It is $`O_C(dJ^{(1-\epsilon)/2}\sqrt{\ln J})`$ for $H\le J^{-\epsilon}$ with $1\lt\epsilon\le3$.

More generally, fix $A>0$. The same bound with implied constant depending on $A,C$ holds whenever

~~~math
         H\le A\,\frac{\ln J}{J},\qquad
         a=\max\{1/8,1024 A\},\qquad n\ge3dJ^{23/4+2a}.
~~~

For $A=2^{-13}$ this is the preceding statement. In the block argument use $u=a\ln J$ and $K=\lfloor J^{3/4+2a}\rfloor$, keeping $N=\lceil dJ^5\rceil$. We still have $Kw\le n$ and $Ke^{-2u}\asymp J^{3/4}$. The proof up to (6) uses no reducedness.

For the resultant argument take

~~~math
                   L=\max\left\{16J,\sqrt{\frac{J\ln J}{H}}\right\},
               \qquad v=\lfloor N/4\rfloor .
~~~

The degree bound used after (5) implies $H\gg(\ln J/J)^3$, so $16J\le L\ll J^2$ and $`\delta_R\ll J^{-4}\ll H`$. In addition,

~~~math
        LH\le \max\{16A,\sqrt A\}\ln J\le u/10
~~~

since $a\ge1024 A$ and $a\ge\sqrt{128 A}$.

### Excluding the primes at which the degree drops

Use only primes $q\in[L,2L]$ with $q\nmid d$ for which $\mathbb Q(\alpha)$ contains no primitive $`q`$th root of unity. The first exclusion removes at most $J/\ln L$ primes. For the second, the compositum of the corresponding cyclotomic fields has degree the product of the $q-1$, which is at most $d$. Thus this exclusion removes at most $J/\ln(L-1)$ primes. Since $L\ge16J$, the prime number theorem leaves $\gg L/\ln L$ primes.

For each remaining prime put $E=\mathbb Q(\alpha^q)$ and $e=[\mathbb Q(\alpha):E]$. As in the [prime choices for two chains](two-chains-and-a-fixed-list-of-polylogarithmic-strides.md#the-prime-choices), $q\nmid e$ and $(\alpha^q)^e$ is the $`q`$th power of the relative norm of $\alpha$. Bézout therefore makes $\alpha^q$ a $`q`$th power in $E$. The root of unity exclusion forces $\alpha\in E$. This proves precisely the degree preservation needed in the argument after (9).

Average over the remaining primes. Keeping the first off-diagonal estimate preceding (10) gives

~~~math
           \|\bar\rho\|^2
               \ll dJ\,\frac{\ln L}{L}+d L(H+\delta_R)
               \ll_A dJ\,\frac{\ln L}{L}
               \ll_A d\sqrt{JH\ln J}.
~~~

Indeed $\ln L\asymp\ln J$ and $`L^2 H=\max\{256 J^2H,J\ln J\}\ll_A J\ln J`$.

For (11) we now have $2qv>w-g$. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) applied to $G$ gives

~~~math
         E_G(2qv)\ll (E_G(w-g)+g)
                   \frac{\ln(2qv/g)}{\ln((w-g)/g)}
                   \ll V .
~~~

Indeed $\ln((w-g)/g)\gg\ln J$ and $\ln q=O(\ln J)$. This restores the bound on $`E_{G'_q}(v)`$ up to an absolute factor, hence (11) still holds.

We keep the degree costs explicitly. The quotient in (11) has degree at most $2qg$. Together with the final $`g(H+\delta_R)`$ term in the proof of (7) this costs at most

~~~math
              (1+2q)g(H+\delta_R)
                 \le 5 Lg(H+\delta_R)
                 \le \tfrac12 ug+o(V).
~~~

The errors from replacing the cyclotomic measures by their optimizing densities are still $O(dV/v)=o(V)$. Thus the proof of (7) gives

~~~math
        \ln|\mathop{\mathrm{Res}}(R,G)|
            \le \tfrac12 V+o(V)+O_A\left(\sqrt{dJ V\,\frac{\ln L}{L}}\right).
~~~

Substituting into (6) and completing the square gives $`\ln Q-C_w\ll_{A,C} dJ(\ln L)/L\ll_{A,C}d\sqrt{JH\ln J}`$. This proves (12), since the Gaussian error in (5) is $o(d/J)$.

### A shorter word when the error is sublinear in the degree

If $HJ\ln J\to0$, (12) holds already at

~~~math
                 n\ge C_1 dJ^4/(\ln J)^2                            \tag{13}
~~~

for a sufficiently large constant depending only on $C$. In fact, for

~~~math
        V_0=dJ^4/(\ln J)^3,\qquad n\ge C_1 V_0
~~~

the same conclusion holds for the **sum of** $`\lceil C_3\ln J\rceil`$ independent binary readings of length $n$ modulo $I$. To check both statements, take

~~~math
         u=1,\quad N=\lceil C_2 dJ^4/(\ln J)^3\rceil,\quad
         K=\lceil C_3\ln J\rceil
~~~

with sufficiently large fixed $`C_2,C_3`$, then take $`C_1`$ large enough for $Kw\le n$ in (13) and $w\le n$ in the multiple-copy version. In the latter take the first $w$ bits of each copy, conditioning on all remaining positions. The Fourier product already has the $`K`$th power used above. The Gaussian error in (5) is $o(d/J)$ by increasing $`C_3`$. The span selection is unchanged. Now $g\le CdJ$ and $`H_G\le(2C/C_2)(\ln J/J)^3`$ because $w-g\ge N/2$. By choosing $`C_2`$ large, this is below the lower bound for a nontorsion factor of degree at most $CdJ$. Thus $G$ is again cyclotomic.

Take $v=\lfloor N/4\rfloor$ and $L=\sqrt{J\ln J/H}$. The new potential error is $`\delta_R\ll dJ/v\ll(\ln J/J)^3\ll H`$. We still have $\ln((w-g)/g)\gg\ln J$ for $g>0$, so the width comparison is unchanged. Also $`\mathcal L_G(v)\ll V`$ since $V\ge g$. In the last resultant estimate the entire degree cost is now $O(g L H)=o(V)$ because $LH=\sqrt{JH\ln J}=o(1)$. The same good primes and square completion give (12).

### Summing the errors through all dyadic powers

Take a reduced nontorsion unit $\beta$ of degree $d$ with $h=\ln M(\beta)\le1$. For each $t=2^i$, $i\ge0$, $th\le1$, apply (1) with $\alpha=\beta^t$, and let the ideal and word length vary within its hypotheses. The **sum of the min-entropy deficits** is $o(dJ)$ over this whole list. Indeed the degree bound used after (5) gives $\ln(1/h)=O(\ln J)$. Returning to $u=(\ln J)/8$ and using $`L_t=\min(J,\sqrt u/(th))`$ we have

~~~math
       \sum_t\frac{\ln L_t}{L_t}
          \ll \frac{(\ln J)^2}{J}+\frac{\ln u}{\sqrt u}=o(1).
~~~

The first term covers $`L_t=J`$. On the other indices the $`L_t`$ double in reverse order starting at a value between $\sqrt u$ and $2\sqrt u$, so the bound follows from the geometric series and its first moment. The error sum also holds for (2) applied to $\beta^t$ with primes $`p_t`$ and depths $`m_t`$ varying subject to $`m_t\ln p_t\le CJ`$, provided $`p_t`$ is bounded by a fixed constant and $`t p_t h\le1`$. Indeed $`L_t`$ then changes by at most a fixed factor.
