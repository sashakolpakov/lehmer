# A uniform distance cover for the roots of the Selmer trinomials

For every $m\ge2$ let $\alpha_m$ be any root of $T^m-T-1$. There is an absolute constant $K$ such that, for every $m$, one can choose at most $K$ positive distances meeting a same-sign pair in **every** nonzero finite signed return at $\alpha_m$. The same cover works at every prime reduction at width $n$ when $n^m3^{(n-1)/2}<p$. In particular it works at the natural width $n=\lfloor\log_2p\rfloor$ whenever $m\ln n=o(n)$. The modulus of every conjugate tends to one as $m\to\infty$: for any fixed $\epsilon>0$, the equation $|z|^m=|1+z|$ excludes both $|z|\le1-\epsilon$ and $|z|\ge1+\epsilon$ for sufficiently large $m$. The cover uses a family of conjugates on one angular interval. [Definition of a distance cover and its growth bound](which-distances-must-occur-within-one-sign-of-an-ordinary-binary-return.md)

## A one-sided test for a cover

Suppose a sequence $u(s)$ on the nonnegative integers has $u(0)=1$ and satisfies $\sum_{s\ge0}d_su(s)=0$ for each return normalized so that $d_0=1$ at the largest exponent, with $s$ increasing back into the earlier sites. Assume there is a finite set $C$ containing zero such that
\[
  \sup_{s\in C\setminus\{0\}} |u(s)|+
                       \sum_{s\notin C}|u(s)|<1.                        \tag{1}
\]
The positive pair distances in $C$ then cover the returns. Otherwise each sign occurs at most once in $C$. Its contribution to the sum has modulus at least $1-\sup_{s\in C\setminus\{0\}}|u(s)|$, which exceeds the maximal modulus of the omitted part. The argument permits arbitrarily many earlier sites.

## An expanding arc and a summable estimate

Choose a small open interval $I$ around angle zero and a smooth nonnegative function $w$, supported in $I$, with positive integral. Write $\varphi_j=2\pi j/m$ modulo $2\pi$. For angles in $I$ let $L_m(\varphi)$ solve
\[
         L_m=\log(1+\exp(i\varphi+L_m/m))
\]
on the logarithm branch real at zero. For large $m$ it is the unique solution in a fixed small disk around $\ln2$, by contraction in $L_m$ there. The implicit-function theorem gives uniformly bounded derivatives of every fixed order on the support of $w$, and $L_m\to\log(1+e^{i\varphi})$ there. Shrink $I$ once so that $\Re L_m\ge\ln r$ for a fixed $r>1$. The numbers
\[
           z_j=\exp(i\varphi_j+L_m(\varphi_j)/m)
\]
on this arc satisfy $z_j^m=1+z_j$. They are conjugates of $\alpha_m$ by Selmer's irreducibility theorem. Thus the weighted average $u_m(s)=\sum_j w(\varphi_j)z_j^{-s}/\sum_j w(\varphi_j)$ satisfies the return equalities in (1). The finite denominator divided by $m$ tends to the positive circle average of $w$. [Selmer, Theorem 1](https://doi.org/10.7146/math.scand.a-10478)

Write $s=am+b$ with $-m/2\le b<m/2$ using integer $a\ge0$. Uniformly for $s\ge0$,
\[
                 |u_m(am+b)|\le C_w\,
                     \frac{(1+a)^2r^{-a}}{1+|b|^2}.                   \tag{2}
\]
The sampled Fourier coefficient has amplitude $w(\varphi)\exp(-(a+b/m)L_m(\varphi))$, extended by zero on the rest of the circle. Its zeroth through second derivatives have sup norm at most a fixed multiple of $(1+a)^2r^{-a}$. Twice integrating by parts bounds its continuous Fourier coefficients by this quantity times $(1+|l|^2)^{-1}$. The discrete average includes only $l\equiv b\pmod m$, and summing the bound on this residue class proves (2).

In addition, $\sup_{s>0}|u_m(s)|\le1-\delta$ for an absolute $\delta>0$ at all large $m$. For $a\ge1$, each term has modulus at most $r^{-(a+b/m)}\le r^{-1/2}$. For $a=0$ and bounded $b\ne0$, the average converges to the normalized $b$-th Fourier coefficient of $w$, of modulus strictly below one because $w$ is positive on an interval. Large $b$ are handled by (2).

Choose fixed integers $A,B$ so that the sum of the majorant in (2) over $a>A$ or $|b|>B$ is below $\delta/2$. Use $C=\{am+b\ge0:0\le a\le A,\ |b|\le B\}$. Equation (1) gives the claim, and the distances are absolute values of $jm+l$ with $|j|\le A$, $|l|\le2B$. This bounds their number independently of $m$. Each of the finitely many smaller $m$ has a positive real root greater than one, so has a finite contiguous cover for all widths by geometric domination; enlarge the absolute bound to include them. Finally $M(T^m-T-1)\le\sqrt3$ by Jensen and Parseval. A nonzero native binary difference through $n$ has nonzero integral norm of absolute value at most $n^m3^{(n-1)/2}$, proving the prime transfer.

The same argument works for a fixed integral two-variable polynomial $F(X,Y)$ if $F(T,T^m)$ is irreducible and $F(e^{i\varphi},Y)$ has a simple analytic root $Y=g(e^{i\varphi})$ on an open arc with $|Y|>1$. In the defining equation for $L_m$ replace $1+\exp(i\varphi+L_m/m)$ by $g(\exp(i\varphi+L_m/m))$. A local logarithm exists because $g$ is nonzero, and the same contraction takes place near its chosen value. The resulting bound on the number of distances depends on $F$ and the chosen arc. Equally, it suffices that every sampled root on the supporting arc belongs to the marked irreducible factor for all sufficiently large $m$. This last hypothesis matters when a specialization has several unrelated factors.
