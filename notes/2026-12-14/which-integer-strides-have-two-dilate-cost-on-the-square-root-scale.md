# Which integer strides have two-dilate cost on the square-root scale?

Let $L_k$ be the limiting minimum of the worse of the two expansion factors at slopes $x$ and $x^k$ in prime fields. The minimum ranges over multipliers of order at least $\lceil\log_2 p\rceil$. Each expansion factor minimizes $|A+yA|/|A|$ separately at $|A|=\lfloor\sqrt p\rfloor$, and the limit is the lower limit over primes. The integer stride $k\ge1$ is fixed before taking this limit.

For **every square stride**, the answer is

~~~math
                    L_{s^2}=(1+2^{1/s})^s,\qquad s\ge1 .
~~~

More generally $L_k>2^{\sqrt k}$, and along any sequence of strides tending to infinity one has $\ln L_k=O(\sqrt k)$ exactly when each stride has a divisor within fixed positive constant factors of its square root. For any specified bound $\ln L_k\le C\sqrt k$ the relative norms of all minimizers belong to an effectively finite list independent of $k$. This gives a degree cutoff for those norms, even though the degrees of the minimizing slopes themselves go to infinity on squares.

## The height of the relative norm

For a nonzero algebraic number $u$ write $D(u)=a\prod_i(1+|u_i|)$, with $a$ the positive leading coefficient of its primitive minimal polynomial and $u_i$ its conjugates. Write $H(u)=\ln M(u)$ and $h(u)=H(u)/\deg u$. At each integer stride $k$ one has

~~~math
           L_k=\min_{u\ \mathrm{nontorsion}}\max\{D(u),D(u^k)\}.
~~~

The finite-catalogue proof at prime strides applies verbatim up to and including this formula. The competitor $u=2$ bounds the cost by $1+2^k$ and the two fixed slopes transfer at the same primes. Primality of the stride is used only afterward to exclude degree loss. Also $D(u)\ge 2^{\deg u}$ by $1+r\ge2\sqrt r$ and the integrality of the leading and constant coefficients. [Finite-catalogue proof](the-two-dilate-minimum-and-the-unrestricted-binary-growth-problem.md#finite-calculation-at-a-fixed-stride)

Put $\beta=u^k$, $E=\mathbb Q(\beta)$, $d=\deg u$, $b=\deg\beta$, $e=d/b$, and $\gamma=N_{\mathbb Q(u)/E}(u)$. Write $c=\deg\gamma\le b$ and $H=H(u)$. Norms give $\gamma^k=\beta^e$, so the height power law gives the exact relations

~~~math
  h(\gamma)=e h(u),\qquad H(\beta)=\frac{k}{e}H,\qquad
  H(\gamma)=\frac{c}{b}H .
~~~

In particular $\gamma$ is nontorsion. If $X$ is the logarithm of the cost of $u$, then $X\ge d\ln2$ and $X>H(\beta)$, since all factors $1+|\beta_i|$ strictly exceed $\max(1,|\beta_i|)$. Hence

~~~math
        X^2> k\ln2\ bH,\qquad bH=\frac{b^2}{c}H(\gamma)
               \ge cH(\gamma).                                      \tag{1}
~~~

For every nonzero nontorsion $v$ one has $\deg(v) H(v)\ge\ln2$. In degree at least two the sharper universal minimum is $3\ln\rho$, with $\rho^3=\rho+1$, $\rho>1$, attained by $\rho$. Here are details of the small numerical input. A nontorsion rational has measure at least two, as does any nonunit. In degree two a nontorsion unit has measure at least the golden ratio by its integer trace and norm. In degrees three through seven the published bound is $M\ge\rho$. In degrees eight through 54 the known minimum over all degrees up to 54 exceeds $7/6$. A power substitution preserves measure and reduces degree, so the primitive census suffices, together with Smyth's bound for nonreciprocals. Both $2\ln((1+\sqrt5)/2)$ and $8\ln(7/6)$ exceed $3\ln\rho$. [Fili and Pottmeyer, proof of Lemma 16](https://math.okstate.edu/people/fili/quant-second-revision.pdf#page=18) · [Mossinghoff, Rhin and Wu, Theorem 1](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth](https://doi.org/10.1112/blms/3.2.169)

For degrees $j\ge64$, Voutier's Corollary 2 gives $jH>2j/(\ln(3j))^3$, increasing in this range and already above $0.88$ at 64. For $55\le j\le63$ his stronger estimate gives $jH>0.56\cdot55(\ln\ln55/\ln63)^3>1$. In both ranges $3\ln\rho<0.85$. Thus (1) gives $L_k>2^{\sqrt k}$ for every $k$. When $b\ge2$ it gives $bH\ge3\ln\rho$ even if $c=1$, since then $bH\ge4\ln2$. [Voutier, bound preceding Corollary 2 and Corollary 2](https://matwbn.icm.edu.pl/ksiazki/aa/aa74/aa7417.pdf#page=4)

## All square strides

For $k=s^2$ the trial slope $u=2^{1/s}$ has degree $s$ by Eisenstein. Its two costs are $U_s=(1+2^{1/s})^s$ and $1+2^s$. The first is at least the second by the binomial expansion. Also $2^{1/s}\le1+1/s$ by convexity on $[0,1]$, so $U_s\le2^s e^{1/2}<2^{s+1}$. Hence any minimizer has $d\le s$.

If $b\ge2$ and $s\ge3$, the cost has logarithm greater than $s^2 bH/d\ge s\ln(\rho^3)$. But $\rho^3=1+\rho>1+2^{1/s}$, contradicting the trial bound. At $s=2$, the case $b\ge2$ forces $d=b=2$ and the cost exceeds $((1+\sqrt5)/2)^4>U_2$. At $s=1$ the degree bound already gives $b=1$.

It follows that $\beta$ is rational. All conjugates of $u$ have identical modulus. If the primitive minimal polynomial has leading coefficient $a$ and constant coefficient $a_0$, then $M(u)=\max(a,|a_0|)$ is an integer at least two. If $d<s$, then $s^2/d>s+1$ and $H(\beta)>(s+1)\ln2$, impossible. Thus $d=s$. The relation $sH=H(\beta)<\ln U_s$ forces $M(u)=2$, since $U_s\le 3^s$. Among the remaining endpoint pairs $(a,|a_0|)$, the pair $(2,2)$ gives $D(u)=2^{s+1}$ and the pairs $(1,2),(2,1)$ each give $D(u)=U_s$. This proves the square formula. In particular

~~~math
  L_{s^2}=2^s\sqrt{2}\,\exp\!\left(\frac{(\ln2)^2}{8s}+O(s^{-3})\right),
  \qquad \liminf_{k\to\infty}\frac{\ln L_k}{\sqrt k}=\ln 2 .
~~~

The expansion follows from $\ln\cosh z=z^2/2+O(z^4)$ at $z=(\ln2)/(2s)$.

## A degree cutoff for the norms and a divisor test

Fix $C>0$ and consider any witness with $X\le C\sqrt k$. Set $B=C^2/\ln2$. By (1), $cH(\gamma)<B$. For $c\ge2$ this implies

~~~math
                       \frac{2c}{(\ln(3c))^3}< B .
~~~

The left side increases to infinity for $c\ge7$, giving a computable last degree. Enumerating the primitive polynomials in these degrees with $M\le e^B$ is finite by the coefficient bound $|a_i|\le\binom ci M$. This gives a finite list for $\gamma$ across all strides. Since $b^2 H(\gamma)/c<B$, the same list gives a computable bound for $b$. The identity $H=bH(\gamma)/c$ now bounds $H$ above and away from zero. From $d\ln2\le X$ and $(k/e)H<X$ we get $e$ within constant factors of $\sqrt k$, depending only on $C$.

For an actual divisor of $k$ put $g=\gcd(e,k)$, $e'=e/g$, $k'=k/g$. The identity $\beta^e=\gamma^k$ gives $\beta^{e'}=\zeta\gamma^{k'}$ for a root of unity $\zeta\in E$. Take integers $u_0,v_0$ with $k'u_0+e'v_0=1$. Then $\delta=\beta^{u_0}\gamma^{v_0}\in E$ satisfies $\delta^{e'}=\zeta^{u_0}\gamma$ and $h(\delta)=h(\gamma)/e'$. The height of a nontorsion element of degree at most the computed bound for $b$ has an effective positive lower bound by Voutier and the rational case. Thus $e'$ is bounded in terms of $C$, and $g=e/e'$ is a divisor within constant factors of $\sqrt k$. The possible $\delta$ also form an effectively finite list by their bounded degrees and heights. In fact $u^g/\delta$ is a root of unity, since $(u^e/\gamma)^k=1$ and $(u^g/\delta)^{e'}=u^e/(\zeta^{u_0}\gamma)$. Thus a divisor of the stride takes each such slope to one of finitely many algebraic numbers up to a root of unity.

Conversely, for any divisor $g$ take $u=2^{1/g}$. Its two costs are $(1+2^{1/g})^g$ and $1+2^{k/g}$. Their logarithms are $O(\max(g,k/g))$. This proves the divisor characterization.

## Requiring the slope to be an algebraic unit

If one minimizes the algebraic cost only over nontorsion units, denote the minimum by $L_k^{\rm unit}$. It exists by the same degree and coefficient bounds using any unit trial. The norm $\gamma$ is now a nontorsion unit, so $c\ge2$. Formula (1) proves a sharp asymptotic lower envelope

~~~math
       \liminf_{k\to\infty}\frac{\ln L_k^{\rm unit}}{\sqrt k}
                               =\sqrt{3\ln\rho\,\ln2}.
~~~

To see sharpness, put $u=\rho^{1/t}$, take $j$ nearest to $3t\ln2/\ln\rho$, and use $k=tj$. The minimal polynomial of $u$ divides $T^{3t}-T^t-1$. Taking all roots of this monic host bounds $D(u)$ above by $\prod_{i=1}^3(1+|\rho_i|^{1/t})^t$. Its logarithm is $3t\ln2+O(1/t)$, since $\sum_i\ln|\rho_i|=0$. The other cost satisfies $D(\rho^j)\le8\rho^j$. These two upper bounds give the asserted constant. The host itself has a signed relation with three terms.

For prime strides the only divisors are one and the stride itself. The square-root characterization excludes slow growth on this scale. A uniform positive lower bound on $q^{-1}\ln L_q$ over large primes would require a stronger tail estimate. [Prime-stride equivalence and current lower bound](the-two-dilate-minimum-and-the-unrestricted-binary-growth-problem.md#why-taking-larger-primes-as-strides-recovers-the-infimum)
