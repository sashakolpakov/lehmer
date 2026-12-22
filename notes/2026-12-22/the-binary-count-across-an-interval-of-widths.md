# The binary count across an interval of widths

## A count from one angular measurement

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit of degree $d$ with log Mahler measure $H\to0$. Define

~~~math
   Z=(9/(4H))^{1/3},\quad L=\ln Z,\quad X=dZL,\quad
   n=\lceil dZ^4 L^2\rceil,\quad \gamma=4^{-1/3},
   \qquad K=\lfloor d/(\gamma Z)\rfloor .
~~~

Take any integer width $N$ such that $\ln(N/d)/L\to\lambda$ with $`1<\lambda\le4`$. At any prime of bit length at least $N$ where $P$ has a root $x$, take the ordinary subset sums of $1,x,\ldots,x^{N-1}$. Let $`W_N`$ be either the log of their number or minus the log of the probability of equality of two independent fair subset sums. All conclusions also apply at a complex root. The prime and root may change with $N$.

As before, $`s_j`$ denotes the sum of the $`j`$th powers of the roots after replacing each exterior root by its reciprocal conjugate. Write

~~~math
 E(y)=\frac1d\sum_{j\le y,\ j\ge1}\frac{|s_j|^2}j,\qquad
 \mathcal A=\frac K{d^2}\sum_{j\ge1}\frac{|s_j|^2}j\,2^{-j/K}.
~~~

The [Abel lower bound](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#the-lower-bound) gives $\liminf\mathcal A\ge\ln2$. If $\mathcal A\to\ln2$, then

~~~math
 \boxed{\displaystyle
   W_N= NH+\left(\frac{\gamma\lambda}{2}+o(1)\right)X
                              \qquad (2\le\lambda\le4).}             \tag{1}
~~~

This includes every $N$ from $\lceil dZ^2\rceil$ to $\lceil dZ^4L^2\rceil$ with $\lambda$ replaced by $\ln(N/d)/L$ and uniform error, by subsequence compactness. The same hypothesis also fixes the count for $`1<\lambda<2`$ up to the error in (3) below. We do not assume any measure bound at smaller degrees.

There is a lower bound across this interval even when $\mathcal A$ is unbounded. Let $`J_P(w)`$ be the log volume of the first $w$ coefficient shifts minus $wH$. Use

~~~math
  t=\frac{2J_P(n)}X,\qquad t_N=\frac{2J_P(N)}X,
  \qquad \sigma=\frac{dE(d)}X,\qquad
  \theta=\min(\lambda-1,1),\qquad
  g(\theta)=\sqrt{\frac{\theta(4-\theta)^3}{27}}.
~~~

**Theorem.** Suppose only $t=O(1)$. Then $t\ge1-o(1)$ and

~~~math
 \boxed{\begin{aligned}
    \min(t_N,\sigma)&\ge1/\sqrt t-o(1),
    \\ (t_N-\sigma)_++g(\theta)/\sqrt t-o(1)
        &\le \frac{2(W_N-NH)}{X}\le t_N+o(1).
 \end{aligned}}                                                       \tag{2}
~~~

In particular this applies whenever $`\ln d-\ln|\mathop{\mathrm{disc}}P|/d=O(ZL)`$ by the [evaluation row bound](the-angular-correction-from-crowded-arcs.md#two-bounds-from-the-discriminant). If this discriminant defect is asymptotic to $ZL$, then $t\to1$ and $`t_N\le1+o(1)`$, so (2) gives $`W_N=NH+(1/2+o(1))X`$ throughout $2\le\lambda\le4$.

Under angular equality the explicit bounds at all these widths are

~~~math
 \gamma(\lambda-1+g(\theta))-o(1)
        \le\frac{2(W_N-NH)}X\le\gamma\lambda+o(1).                   \tag{3}
~~~

Here $g(1)=1$. The extra term $\gamma g(\theta)$ improves the lower bound obtained by [retaining clustered rows](ordinary-binary-entropy-from-a-positive-proportion-of-clustered-roots.md#retaining-the-logarithm-at-longer-widths). Despite the exact range (1), $X/N\to0$ for each fixed $\lambda>1$. The estimate does not give a uniform positive growth rate at these widths.

## Identifying a polynomial at the shorter width

We give the changes to the [two-cutoff proof (14)–(19)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#the-lower-bound-without-a-degree-record). We retain $n$ for the auxiliary powered polynomials throughout. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $`J_P(N)\le J_P(n)+o(X)`$ even if $N>n$ since then $\ln(N/n)=o(L)$. The bound $t\ge1-o(1)$ follows from (14) at the link. Write $`u_N`$ for the collision entropy and $`\delta=u_N/N`$. The projection volume bound (9) there gives

~~~math
             u_N\le\ln Y_N\le NH+J_P(N)+O(dL),
             \qquad \delta\le Z^{1-\lambda+o(1)},
~~~

where $`Y_N`$ is the number of sums. We have $\delta>0$ and the order of $x$ is at least $N$ by the norm bound $`2^d e^{NH}<p`$ at a prime.

The [single logarithm collision theorem (1)](../2026-12-21/the-collision-bound-with-a-single-logarithm.md#ordinary-collision-cost-at-the-short-length) gives a monic unit polynomial $G$ vanishing at the reading, of degree $D$. With $`H_G=\ln M(G)`$ and $`J'=J_G(N-D)`$ it gives

~~~math
       D L\ll J'\ll u_N,\qquad
       u_N=NH_G+J'+O(J'/L+N e^{-c/\sqrt\delta}).
~~~

The last exponential error is $o(X)$ since $\lambda>1$. We have $P\mid G$. Indeed in the prime case $`D_G(N-D)`$ and $`D_P(N-d)`$, the corresponding log volumes before subtraction, are both $o(N)$ and $`D+d<N`$. If the polynomials were coprime, the [shift index inequality](../2026-12-21/an-explicit-fourth-root-constant-at-every-degree.md#a-volume-bound-allowing-extra-factors) would bound the log absolute resultant by $o(N)$, whereas $p$ divides it. In the complex case divisibility is automatic.

Consequently $`H_G\ge H`$, and the upper bound on $`u_N`$ gives $J'=O(X)$ by absorption. By concavity $`J_G(N)-J'=O(DJ'/(N-D))=o(X)`$. Thus for $B=G/P$ and $l=\deg B$,

~~~math
 \begin{gathered}
         D=O(dZ),\qquad H_B=O(X/N),\qquad
                J_G(N),J_B(N)=O(X),
                  \\ u_N=NH_G+J_G(N)+o(X).                             \tag{4}
 \end{gathered}
~~~

For $`J_B`$ use the signed sum estimate as after (11) of the two-cutoff proof. The same [entropy comparison (11)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#a-consequence-with-no-degree-record-assumption) now gives $`u_N\ge u_N^{\mathbb C}-o(X)`$ from (4). We may work at a complex root and remove pure substitutions. In fact for $`P(T)=P_0(T^a)`$ the collision cost and the two shift volumes split over the $a$ residue classes. The two rounded lengths in each split differ by one and the excesses differ by $o(X/a)$ by concavity, since each is $O(X/a)$ and the lengths tend to infinity. The normalized $E(d)$ is unchanged. The hypotheses and (2) thus pass through this splitting.

## Separating the two widths

Assume now that $P$ has no pure substitution. Use the notation for measures, optimizers and the logarithmic kernel from [the density formula (6)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#passing-from-a-fourier-cutoff-to-the-shift-determinant). At $\lfloor N/2\rfloor$ take the optimizing densities $`\nu_P,\nu_B`$, with errors $`\delta_P,\delta_B=O(dZ/N)`$. We have

~~~math
 \begin{aligned}
 J_G(N)&\ge J_P(N)+\tfrac12\mathcal E(\nu_B)
                             +\mathcal B(m_P,\nu_B)-o(X),
 \\ \sum_{j>T}\frac{|\widehat{\nu_B}(j)|^2}j
                   &\ge (\lambda-1)lL-o(X),\qquad T=\lceil dZ\rceil .
 \end{aligned}                                                       \tag{5}
~~~

The first line is the sum of optimizers as in (15), using $`d\delta_B=o(X)`$. For the second repeat [the coupling proof of (16)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#energy-forced-by-the-extra-roots-above-the-long-cutoff) with smoothing parameter $L^2/N$. By (4) the discarded mass costs $`O((H_B+\delta_B)N/L^2+l/L)=o(dZ)`$. Integrate the triangles from $TL^3$ to $N/L^4$, a logarithmic length of $(\lambda-1+o(1))L$. The same bound $O((l^2+TX)/(TL^3))=o(X)$ removes all lower modes.

Use precisely the vectors $`z,y,u_q`$ from [the arithmetic comparison (17)–(19)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#the-powered-polynomials-at-their-own-widths). For $z$ choose $`m_P`$ or $`\nu_P`$ according as $`\sigma\le t_N`$ or $`\sigma>t_N`$, and put $`y=v_T(\nu_B)`$. Thus

~~~math
 \|z\|^2\le(\min(t_N,\sigma)+o(1))ZL,\quad
 \|y\|^2=O(ZL),\quad
      \mathcal B(m_P,\nu_B)\ge d\langle z,y\rangle-o(X).
~~~

The last error is $`O(l(1+\delta_P))=o(X)`$. The prime vectors $`u_q`$ still use optimizers of $`U_q`$ at $w=\lceil d Z^2L^4\rceil$ and the diagonal bound is still $(t+o(1))ZL$. In particular the first two lines of (19) remain valid with the new $`\delta_P=o(1)`$.

### When an extra factor is also a powered factor

We can no longer assume $B$ coprime to $`U_q`$. We show that the last line of (19) still gives the required upper bound after averaging. Use the odd primes through $Y=cZ^2 L$ for fixed $c>0$. Recall $`e=d/\deg P_q`$ with $`P_q`$ the minimal polynomial of $\alpha^q$ for a root $\alpha$ of $P$.

When $e=1$, $`U_q=P_q`$ has degree $d$. When $e>1$,

~~~math
                  U_q(T)=P_{q^2}(T^q),\qquad h_q=q/e .
~~~

In this case $`P_q`$ occurs once and every other irreducible factor of $`U_q`$ has degree $d$. Indeed $F=\mathbb Q(\alpha^q)=\mathbb Q(\alpha^{q^2})$ and $`\mathbb Q(\alpha)=F(\zeta_q)`$ for a primitive $`q`$th root of unity, by the [prime square and relative norm argument](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-forced-correlations). A root above $\alpha^{q^2}$ other than $\alpha^q$ has the form $`\alpha^q\zeta_q^j`$ with $q\nmid j$. It generates a field containing $F$ by taking its $`q`$th power, hence containing $`\zeta_q`$. Every factor has such a representative above $\alpha^{q^2}$ by conjugation, apart from $`P_q`$ itself.

Omit each prime for which $B$ shares a degree $d$ factor with $`U_q`$. The lists are disjoint by height, so at most $l/d=O(Z)$ primes are omitted. This changes none of the leading prime sums, since there are order $Z^2$ primes and each normalized summand is $O(1/Z^2)$. For a remaining prime with $e>1$, separate the single $`P_q`$ from the list in the pairing with $`\nu_B`$. For this term we use

~~~math
        J_{P_q}(N)=O(X/e),\qquad
        \mathcal B(\nu_B,m_{P_q})\le C X/\sqrt e .                  \tag{6}
~~~

Indeed [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) gives $`eJ_{P_q}(N)\le J_P(2qN)+d q H/e=O(X)`$ by width comparison. Take the optimizer for $`P_q`$ at $N$. Its energy is $O(X/e)$, and replacing $`m_{P_q}`$ by it in the upper estimate costs at most $O((N+l)X/(eN))$ from the nonnegative potential error in (6) of the density proof. Cauchy–Schwarz proves (6).

In detail, after the minorant and the replacement of the powered optimizer by $`m_{U_q}/h_q`$, the last pairing in (19) costs at most

~~~math
 d\langle y,u_q\rangle\le
   l qH+d(H_B+\delta_B)+l\epsilon_q+dl(\ln2)/T
                         +\frac{C X}{h_q\sqrt e}\,1_{e>1}.
~~~

The part other than $`P_q`$ uses coprimality and the folded resultant bound. For $e=1$ the entire list is coprime. With $`\eta_q=(1-q/Y)_+/Z`$ the extra cost sums to $o(X)$, since

~~~math
        \sum_{q\le Y,\ e>1}\frac{\eta_q}{h_q\sqrt e}
          \le\frac1Z\sum_{q\le Y,\ q\ {\rm prime}}q^{-1/2}
          \ll\frac{\sqrt Y}{Z\ln Y}=o(1).
~~~

The prime estimate follows by partial summation from the prime number theorem used in the two-cutoff proof. Also $`d(H_B+\delta_B)\sum_q\eta_q=O(XdZ/N)=o(X)`$.

## Optimizing the lower bound

On a subsequence write $t$ for its limiting value and $s$ for the limit of $`\min(t_N,\sigma)`$. With $`v=\sum_q\eta_q u_q`$ over the retained primes, we have proved all the estimates needed for

~~~math
 \begin{aligned}
     \|z+a v\|^2&\le
       \big(s-ac+a^2(ct/6+3c^3/32)+o(1)\big)ZL,
      \\ ad\langle y,v\rangle&\le (3ac^2/16)lL+o(X)
 \end{aligned}                                                       \tag{7}
~~~

for every fixed $a,c>0$. Setting $c=4\sqrt t/3$, $a=2/(c\sqrt t)$ in the first line gives $s\ge1/\sqrt t$. To control cancellation choose instead

~~~math
      r=\sqrt{\theta(4-\theta)/3},\qquad
      c=\frac{4\sqrt t}{3}\frac{\theta}{r},\qquad
      a=\frac{2r}{c\sqrt t}.
~~~

Then $3ac^2/16=\theta/2$ and

~~~math
        ac-a^2(ct/6+3c^3/32)
              =\frac{2r-r^3/(2\theta)-r\theta/2}{\sqrt t}
              =\frac{g(\theta)}{\sqrt t}.
~~~

By (5) the higher modes pay at least $\theta lL/2-o(X)$ in the half energy. Below $T$ use $`d\|y\|^2/2+d\langle z+a v,y\rangle\ge-d\|z+a v\|^2/2`$. Substitution in (5) gives

~~~math
       2J_G(N)\ge 2J_P(N)-\big(s-g(\theta)/\sqrt t\big)X-o(X).
~~~

This and (4) prove (2).

## Equality throughout the interval

Assume $\mathcal A\to\ln2$. Put $R=dZ^3L^2$ and $`R_N=N/Z`$. The [Fourier cutoff formula (4)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#passing-from-a-fourier-cutoff-to-the-shift-determinant) gives

~~~math
             t=\frac{E(R)}{ZL}+o(1),\qquad
             t_N=\frac{E(R_N)}{ZL}+o(1).
~~~

For the second application use the same proof with $`N,R_N`$ replacing $n,R$. Indeed $`R_N/K=Z^{\lambda+o(1)}`$, the tail estimate costs $`O(\sqrt{(dZ/R_N)d(N+d)})=O(dZ)`$, and the narrower smoothing cutoff $`\lfloor R_N/L\rfloor`$ still gives density $O(N/\sqrt L)$ after deletion. The potential error times $N$ is $O(X/\ln(N/d))=O(dZ)$. All other errors use only $E(K)=O(Z)$ and $O(L)$ dyadic bands.

For fixed $`0<\epsilon<1`$ take $M=\lfloor(1-\epsilon)K\rfloor$. By [angular rigidity (2)–(3)](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#the-lower-bound) we have $E(M)=o(Z)$ and the triangular sum $V(M)=1+o(1)$ in that notation. The [triangular inequalities (5)](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#recovering-local-mass-from-a-long-sum) imply

~~~math
         \limsup\sigma\le\gamma,\qquad
         \limsup t\le4\gamma,\qquad
         \limsup t_N\le\lambda\gamma
~~~

by using $M$ as lower cutoff and then letting $\epsilon\downarrow0$. Since $\sigma^2t\ge1-o(1)$ by (2) and $4\gamma^3=1$, we have $\sigma\to\gamma$ and $t\to4\gamma$. Use the same triangular inequality from $`M'=\lfloor R_N\rfloor`$ to $R$ if $`M'<R`$. Here $V(M')/M'\le (1/M+1/M')V(M)$. Therefore $`\limsup(t-t_N)\le(4-\lambda)\gamma`$, giving $`t_N\to\lambda\gamma`$. Insert these limits in (2), using $1/\sqrt{4\gamma}=\gamma$, to obtain (3) and (1).
