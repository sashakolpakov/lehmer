# A degree 318 cutoff for five-term reciprocal polynomials at six fifths

Let $u>v\ge1$ be coprime integers, let $a,b$ be nonzero integers and put

~~~math
 P(X)=X^{2u}+aX^{u+v}+bX^u+aX^{u-v}+1,\qquad A=|a|.
~~~

If $M(P)\le6/5$, then $u\le69$ for $A=1$ and $u\le159$ for $A\ge2$. Thus every such polynomial has degree at most 318. For exponents with a common divisor, the result applies after removing the power substitution, which preserves the measure. It also bounds the degree of an irreducible factor whose cofactor is cyclotomic and whose distinct roots have nontorsion quotients. In that case a nontrivial power substitution in the host would give distinct nontorsion roots with torsion quotient belonging to the same factor. An earlier estimate gave degree 4094 at the same threshold. [Previous degree bound and coefficient restrictions](../2026-12-14/the-degree-cutoff-for-reciprocal-polynomials-with-three-coefficient-runs.md#a-finite-cutoff-for-every-five-term-cyclotomic-multiple-at-six-fifths)

At $M(P)\le5/4$ the corresponding cutoffs are $u\le224$ for $A=1$ and $u\le167$ for $A\ge2$. The total degree bound is 448.

## A formula for the specialization error

Write $m=\ln M$ and $F(Z,W)=Z+Z^{-1}+a(W+W^{-1})+b$. For $0\le t\le\pi$ set $g(t)=-(b+2\cos t)/(2a)$, and use normalized measure $dt/\pi$ on this interval. Conditional on $X^u=e^{it}$ on the circle, the $u$ possible values of $X^v$ are equally spaced since $\gcd(u,v)=1$. Their cosine product gives

~~~math
 m(P)=\ln A+\frac1u\int_0^\pi
         \ln\!\left(2|T_u(g(t))-\cos(vt)|\right)\frac{dt}{\pi}.
~~~

Indeed $T_u(\cos s)=\cos(us)$, and the leading coefficient of $T_u$ is $2^{u-1}$. Thus $2(T_u(z)-\cos(vt))$ is the product of $2(z-\cos s)$ over the conditional angles, with multiplicities. Evenness reduces the integral to the displayed interval. By Jensen in $W$,

~~~math
 m(F)=\ln A+\int_{|g|>1}\eta(t)\,\frac{dt}{\pi},
 \qquad \eta=\mathop{\rm arcosh}|g|.
~~~

On $|g|>1$, one has $2|T_u(g)-\cos(vt)|\ge e^{u\eta}(1-e^{-u\eta})^2$. For $0<y\le1$, the condition $0<\eta\le y$ puts $\cos t$ in at most two intervals of length $A(\cosh y-1)\le Ay^2$. If $0\le t_1<t_2\le\pi$, then $\cos t_1-\cos t_2\ge2(t_2-t_1)^2/\pi^2$ by the sine difference formula. The normalized measure of $0<\eta\le y$ is therefore at most $`2\sqrt A\,y`$, a bound valid also for $y\ge1$. Integrating the distribution function gives $\int_{|g|>1}e^{-lu\eta}dt/\pi\le2\sqrt A/(lu)$. Expanding $-\ln(1-e^{-u\eta})$ into its positive series and using $\sum_{l\ge1}l^{-2}<2$ bounds this part of $m(F)-m(P)$ by $8\sqrt A/u^2$.

On the interval $`E=\{|g|<1\}`$ put $\psi=\arccos g$. Here $2|T_u(g)-\cos(vt)|$ equals the product of $|1-e^{i(u\psi+vt)}|$ and $|1-e^{i(u\psi-vt)}|$. For each choice of sign, we bound the integrals of the Fourier harmonics

~~~math
       J_l^\pm=\int_E e^{il(u\psi(t)\pm vt)}\,\frac{dt}{\pi},
       \qquad l\ge1 .
~~~

Direct differentiation gives

~~~math
 |\psi''(t)|=\frac{2|L(\cos t)|}{[4A^2-(b+2\cos t)^2]^{3/2}},
 \qquad L(z)=-2bz^2+(4A^2-b^2-4)z-2b .
~~~

For $\delta>0$, remove from the cosine coordinate the intervals of radius $\sqrt{\delta/2}$ about the real parts of both roots of $L$. Their preimages have total normalized measure at most $2\delta^{1/4}$ by the cosine difference bound. On the remaining at most three intervals $|L|\ge\delta$ since $|b|\ge1$, so $|\psi''|\ge\delta/(4A^3)$.

On any interval where $|f''|\ge\lambda>0$ with fixed sign, $\left|\int e^{if(t)}dt\right|\le8/\sqrt\lambda$. The part where $|f'|<\sqrt\lambda$ has length at most $2/\sqrt\lambda$. On each of the two other intervals integration by parts bounds the integral by $3/\sqrt\lambda$, since $1/f'$ is monotone. Apply the estimate first on compact subintervals of $E$ and then pass to the endpoints. It gives

~~~math
 |J_l^\pm|\le2\delta^{1/4}+\frac{16A^{3/2}}{\sqrt{lu\delta}}
           \le 8\sqrt A\,(lu)^{-1/6}
          \qquad\big(\delta=16A^2(lu)^{-2/3}\big).
~~~

For $0<r<1$, the Fourier series of $\ln|1-re^{iz}|$ converges absolutely with terms $-r^l\cos(lz)/l$. The displayed bound and $\sum_{l\ge1}l^{-7/6}\le7$ bound each integrated series below by $-56\sqrt A/u^{1/6}$. As $r$ tends to one, apply Fatou's lemma to $\ln2-\ln|1-re^{iz}|\ge0$. This gives the same lower bound for each integrated logarithm on $E$. Combining the two integrals with the preceding estimate outside $E$ proves

~~~math
                 m(P)\ge m(F)-120\sqrt A/u^{7/6}.                         \tag{1}
~~~

## The smaller error at unit coefficient

For $A=1$ and $1\le|b|\le3$, completing the square gives $|L(z)|\ge |b|(16-b^2)/8\ge15/8$ on the real line. Thus $|\psi''|\ge15/32$ throughout $E$. The same integral estimate on this single interval gives $|J_l^\pm|\le(8/\pi)\sqrt{32/15}(lu)^{-1/2}<4(lu)^{-1/2}$. For $|b|\ge4$ the interval is empty. Summing with $\sum l^{-3/2}\le3$ now gives

~~~math
                m(P)\ge m(F)-24/u^{3/2}-8/u^2 \qquad (A=1).              \tag{2}
~~~

The two-torus integral satisfies $m(F)>(\ln2)/3$ for all the indicated coefficients. This follows by integrating the chords of the concave function $\mathop{\rm arcosh}(1/2+\cos t)$ from zero to $\pi/3$. Its margin over $\ln(6/5)$ is greater than $17/375$ since $\ln(125/108)\ge17/125$. At $u\ge70$ the error in (2) is less than $24/(70\cdot8)+8/4900<17/375$. [Torus integral and chord bounds](../2026-12-14/the-degree-cutoff-for-reciprocal-polynomials-with-three-coefficient-runs.md#a-finite-cutoff-for-every-five-term-cyclotomic-multiple-at-six-fifths)

Finally $m(F)\ge\ln A$ by the formula above. The sparse coefficient estimate gives $A\le4$ at $M(P)\le6/5$, since the second nonzero coefficient satisfies $A\le4M(P)$. For $u\ge160$ we have $u^{7/6}>360$. For $A=2$ the error in (1) is then less than $1/2\le\ln(5/3)$, and for $A=3,4$ it is less than $2/3<\ln(5/2)$. Both statements contradict $M(P)\le6/5$, completing the cutoff. [Akhtari and Vaaler, Theorem 1.1](https://arxiv.org/abs/1810.12413)

At the threshold $5/4$ the same coefficient bounds give $A\le5$ and $|b|\le7$, the latter from $|b|\le6M(P)$. The torus margin $(\ln2)/3-\ln(5/4)=\tfrac13\ln(128/125)$ is at least $1/128$. The error in (2) is less than $1/128$ at $u\ge225$. For $u\ge168$ we have $u^{7/6}>378$. At $A=2$ the error in (1) is then less than $120\sqrt2/378<6/13\le\ln(8/5)$, and for $3\le A\le5$ it is less than $120\sqrt5/378<14/17\le\ln(12/5)$. The logarithmic comparisons use $\ln x\ge 2(x-1)/(x+1)$ for $x\ge1$.

## The exact threshold for a finite degree cutoff

Over the whole primitive five-term family above, the smallest measure at half-degree $u$ tends to

~~~math
 M_*=\exp\!\left(\frac1\pi\int_0^{\pi/3}
            \mathop{\rm arcosh}(1/2+\cos t)\,dt\right)
       =1.28573486429\ldots .
~~~

For every $`1<T<M_*`$, the condition $M(P)\le T$ implies the explicit cutoff

~~~math
                 u\ \le
          \ \left(\frac{120\sqrt{4T}}{\ln(M_*/T)}\right)^{6/7}.              \tag{3}
~~~

For $A\ge2$, Jensen gives $`m(F)\ge\ln2>\ln M_*`$, since the defining integral is at most $\mathop{\rm arcosh}(3/2)/3$. For $A=1$, changing signs of torus variables and of the polynomial reduces the computation to $a=1$ and $b=|b|$. The integrand is $\mathop{\rm arcosh}(\max(1,|b|/2+\cos t))$, since $|b|/2+\cos t\ge-1/2$. It increases weakly with $|b|$, and gives $`\ln M_*`$ when $|b|=1$. Formula (1) and $A\le4T$ now give (3). Thus the lower limit of the minima is at least $`M_*`$. At each $u$ the minimum exists since bounded measure bounds both integer coefficients.

For the reverse inequality choose $a=b=v=1$ at every $u\ge2$. The circle images $(X^u,X)$ become equidistributed on the two-torus, since each fixed nonconstant torus character has zero average on them eventually. Majorize $\ln|F|$ by the continuous function $\ln\max(\varepsilon,|F|)$, take the upper limit and let $\varepsilon\downarrow0$. Monotone convergence after subtracting from a constant gives $`\limsup m(P)\le m(F)=\ln M_*`$.

At $`T=M_*`$ there are already infinitely many primitive examples below the threshold. For the same family, along $u\equiv3\bmod6$ one has

~~~math
  m(P)=\ln M_*-
       \frac{3^{1/4}\zeta(3/2)}{\sqrt{2\pi}}\,u^{-3/2}
        +o(u^{-3/2}).                                                       \tag{4}
~~~

Indeed outside $E$ the correction is $O(u^{-2})$ in absolute value. The lower bound above used $2\ln(1-e^{-u\eta})$ before dividing by $u$. The upper bound $2\ln(1+e^{-u\eta})\le2e^{-u\eta}$ follows from the same cosine product and the same Laplace estimate. On $E$, the Abel limit for each of the two integrated log-sines equals its ordinary integral. Fatou gave the lower inequality and integrability above. The reverse inequality follows from $|1-re^{iz}|^2=(1-r)^2+r|1-e^{iz}|^2\ge r|1-e^{iz}|^2$. Absolute convergence of the integrated Fourier series follows from the bound on $J_l^\pm$ in (2). The contribution on $E$ is therefore $-u^{-1}\sum_{l\ge1}\mathop{\rm Re}(J_l^++J_l^-)/l$.

Here $E=(\pi/3,\pi]$ up to endpoints and $\psi(t)=\arccos(-1/2-\cos t)$. Near $\pi$ one has $\psi(\pi-w)=\pi/3+w^2/\sqrt3+O(w^4)$. For fixed $l$, away from $\pi$ the inverse phase has derivative $1/\psi'$ of bounded variation, tending to zero at $\pi/3$. Indeed $\psi'$ is negative and monotone by the fixed sign of $\psi''$, and its modulus tends to infinity there. Integration by parts with the bounded-variation amplitude $e^{\pm ilt}/\psi'(t)$ bounds that part by $O_l((lu)^{-1})$.

On a fixed small terminal interval use $y=\sqrt{\psi(\pi-w)-\pi/3}$. Its Jacobian $dw/dy$ is smooth with value $3^{1/4}$ at zero. The amplitude after substitution hence equals $3^{1/4}(-1)^l+yB_l(y)$ with $B_l$ smooth. Integration by parts against $d(e^{iluy^2})$ gives $O_l((lu)^{-1})$ for the second term. For the constant term the half-line Fresnel integral of $e^{iluy^2}$ is $e^{i\pi/4}\sqrt{\pi/(lu)}/2$, by Gaussian integration with a positive damping parameter tending to zero. Truncation at the fixed positive endpoint costs $O((lu)^{-1})$ by integration by parts. With normalization $1/\pi$ this proves

~~~math
 J_l^\pm =
  \frac{3^{1/4}(-1)^l e^{ilu\pi/3+i\pi/4}}{2\sqrt{\pi lu}}
        +O_l((lu)^{-1}).
~~~

The factor $(-1)^l e^{ilu\pi/3}$ is one along $u\equiv3\bmod6$. The bound $`\sqrt u\,|J_l^\pm|/l\le4l^{-3/2}`$ permits dominated convergence over all harmonics, giving (4). Consequently a degree cutoff for $M(P)\le T$ in this primitive five-term family exists precisely for $`T<M_*`$.

For the same specialization Condon computed values through degree parameter 1600 and identified numerically a leading term of order $u^{-3/2}$ depending on $u$ modulo six. The harmonic estimate above gives its coefficient in every residue class. For $r=0,\ldots,5$, fixed while $u$ tends to infinity through $u\equiv r\bmod6$, it gives

~~~math
 \lim u^{3/2}\big(m(P)-\ln M_*\big)
  =-\frac{3^{1/4}}{\sqrt\pi}
      \sum_{l\ge1}\frac{\cos\big(\pi/4+\pi l(1+r/3)\big)}{l^{3/2}} .
~~~

Indeed the factor $(-1)^l e^{ilu\pi/3}$ in the endpoint integral is constant on each residue class. The same summable majorant applies to all six. The value of $`M_*`$ is the classical two-variable measure studied by Boyd and Mossinghoff, and by Rogers and Zudilin. [Condon, Section 9.3](https://arxiv.org/pdf/1111.0241#page=22) · [Boyd and Mossinghoff](https://doi.org/10.1080/10586458.2005.10128936) · [Rogers and Zudilin](https://arxiv.org/abs/1102.1153)
