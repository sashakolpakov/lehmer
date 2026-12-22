# Ordinary binary entropy from a positive proportion of clustered roots

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$. Write $d=\deg P$, $H=\ln M(P)$ and suppose $H\to0$. Use independent fair bits $`B_i`$, count distinct ordinary sums by $`Y_N`$ and write $`u_N`$ for the collision entropy in nats. Thus, for $`X_N=\sum_{i=0}^{N-1}B_i\alpha^i`$ and an independent copy $`X'_N`$,

~~~math
     \ln Y_N\ge \mathsf H(X_N)\ge u_N=-\ln\Pr(X_N=X'_N).
~~~

The bounds below also hold in a prime cycle at any reading for which equality of two binary sums there implies their equality at $\alpha$, on the positions in question. Only this direction is needed for the collision bounds.

## Bounds from an angular measurement

Use the [angular notation and estimates](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md) with the unconditional choice of $\gamma$. In particular

~~~math
 \begin{gathered}
 Z=(9/(4H))^{1/3},\quad L=\ln Z,\quad
 \gamma=4^{-1/3},\quad K=\lfloor d/(\gamma Z)\rfloor,
 \\ s_j=\sum_{P(z)=0}\left(\frac z{\max(1,|z|)^2}\right)^j,
 \qquad F(r)=\frac1d\sum_{j\ge1}\frac{|s_j|^2}{j}r^j .
 \end{gathered}
~~~

Suppose that for a fixed finite $A$,

~~~math
               \limsup \frac Kd F(2^{-1/K})\le A .                  \tag{1}
~~~

The angular lower bound gives $A\ge\ln2$. Define $\beta\ge\gamma$ and $`\lambda_*`$ by

~~~math
     A=-\frac\beta\gamma\ln(1-2^{-\gamma/\beta}),
          \qquad \lambda_*=\max(1/\beta,1/\beta^3).
~~~

The expression for $A$ increases strictly from $\ln2$ to infinity.

**Theorem.** For every fixed $`0<\lambda<\lambda_*`$, there are constants $c,C>0$ depending only on $A,\lambda$ such that eventually, for $1\le N\le dZ^\lambda$,

~~~math
  \boxed{\displaystyle
        u_N\ge c\min(N,dZ),\qquad
        u_N\ge N\left(\ln2-C\exp(-c dZ/N)\right).}                   \tag{2}
~~~

The second lower bound per bit holds on **every nonempty subset** of the $N$ positions. If $\lambda>1$, then also

~~~math
  \boxed{\displaystyle
    u_N\gg dZ\left(1+\ln\frac N{dZ}\right)
                         \qquad(dZ\le N\le d Z^\lambda).}           \tag{3}
~~~

In particular the [fixed margin (11)](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#clustering-well-above-the-equality-value) is just the range $`\beta<1`$. Throughout this range the collision entropy per bit tends to $\ln2$ at **every** $N=o(dZ)$, and stays bounded below by a positive constant at $N=\lfloor dZ\rfloor$. The [unconditional fourth root estimate (1)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-second-term-in-the-fourth-root-bound) gives a rate of order $(L/Z)^{3/4}$ at this last width.

**At angular equality** $A=\ln2$, or alternatively under $E(K)=o(Z)$ in the angular notation, we have for every fixed $`1<\lambda<4`$

~~~math
   \begin{aligned}
    u_{\lfloor dZ^\lambda\rfloor}
          &\ge \left(\frac{\gamma(\lambda-1)}2-o(1)\right)dZL,
    \\ \ln Y_N &\ge NH+\left(\frac{3\gamma}2-o(1)\right)dZL
                                     \qquad(N\ge dZ^4).
   \end{aligned}                                                     \tag{4}
~~~

The coefficient $3\gamma/2$ exceeds the unconditional leading coefficient $1/2$ in the [excess bound (2)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md). That earlier excess estimate starts at a width comparable to $dZ^4L$, whereas (4) starts at $dZ^4$. The [count from the angular sum](recovering-the-ordinary-binary-count-from-the-angular-sum.md#the-result-in-a-prime-cycle) gives coefficient $2\gamma$ under angular equality at width $\lceil dZ^4L^2\rceil$, including reductions at every prime of at least that bit length. The angular hypothesis is substantive. No uniform bound in (1) has been shown here, and even (4) allows the rate at arbitrary longer widths to decrease to $H$.

## Locating the groups

We give details for the extension of the angular argument to arbitrary finite $A$. Use the folded probability $\mu$ and $`\rho=\mu*\widetilde\mu`$ from [the proof of (5)](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#recovering-local-mass-from-a-long-sum). Recall

~~~math
  \begin{aligned}
     E(y)&=\frac1d\sum_{1\le j\le y}|s_j|^2/j,
       & V(y)&=1+2\sum_{1\le j\lt y}(1-j/y)|s_j|^2/d^2,
     \\ \sigma&=E(d)/(ZL),&
     \tau&=E(dZ^3L^2)/(ZL).
  \end{aligned}
~~~

Equation (1) gives $E(K)=O(Z)$, so $V(K),\sigma,\tau$ are bounded and $\sigma^2\tau\ge1-o(1)$ by (4)–(5) of that proof. Choose

~~~math
                 \lambda<\lambda_0<\lambda_1<\lambda_*,
          \qquad M=\lfloor K Z^{\lambda_1}\rfloor .
~~~

We claim that $\liminf K V(M)/M>0$. Suppose this ratio tends to zero along a subsequence. Pass further so $\sigma,\tau$ converge and $V(tK)$ converges to $`V_*(t)`$ at every $t>0$. Indeed the functions are locally bounded by the integer multiple estimate and locally equicontinuous, since $`\sum_{j\le bK}|s_j|^2/d^2\le V(2bK)`$ bounds their slopes on intervals bounded away from zero. Put

~~~math
                    \kappa=\inf_{t>0}\gamma V_*(t)/t .
~~~

By (6) of the angular proof $\kappa\ge\gamma$. At $K'=\lfloor d/(\kappa Z)\rfloor$ we have $\liminf V(tK')\ge t$ for every fixed $t>0$ and $E(K')=O(Z)$. Therefore the [Poisson comparison (7)–(10)](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#a-positive-polynomial-below-the-poisson-kernel) at $K'$ applies. Use a fixed parameter $u>(\gamma/\kappa)\ln2$ and then let it decrease to that value. Monotonicity in the radius gives

~~~math
     A\ge-\frac\kappa\gamma\ln(1-2^{-\gamma/\kappa}),
                  \qquad \kappa\le\beta.
~~~

Split the first estimate of (5) in the angular proof at $\lfloor tK\rfloor$ and at $M$ when the terminal width exceeds $M$. The part up to the first cutoff is $`O_t(Z)`$ and the part above $M$ is $o(ZL)$ by the assumed vanishing. Taking the infimum over fixed $t$ gives

~~~math
          \lim\sigma\le\min(1,\lambda_1)\kappa,\qquad
          \lim\tau\le\lambda_1\kappa.
~~~

This contradicts $\sigma^2\tau\ge1-o(1)$ since $`\min(1,\lambda_1)^2\lambda_1\beta^3<1`$.

Set $`w=1/(K Z^{\lambda_0})`$. We now have $Mw\to\infty$, $Kw\to0$ and $`\liminf K\rho\{\|x\|\le w\}>0`$ by the same Fejér kernel estimate as [angular (12)](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#why-two-widths-have-to-differ). The argument of [angular (13)–(14)](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#small-exceptional-sets-cannot-supply-the-pairs) uses only $E(K)=O(Z)$. It shows that a part of $\mu$ with mass $o(1)$ contributes $o(1/K)$ to these pairs.

Couple $\mu$ to the actual conjugates as in that proof. Discard roots with absolute log radius above $w$ and Poisson displacements above $w$. The discarded probability is $O(H/(dw))=o(1)$ since $`\lambda_0<4`$. The underlying arguments of the remaining pairs are within $3w$ in turns. We can also retain only roots from cells of a partition into $K$ equal arcs containing at most $C d/K$ roots of absolute log radius at most $w$, for some sufficiently large constant $C$. Indeed for a threshold tending to infinity in place of $C$, the mass of such roots in overfull cells tends to zero. To see this, their displaced points, outside the discarded event, lie in the union of the cells enlarged by $w$. This union meets $o(K)$ cells, and $`\sum_I\mu(I)^2=O(1/K)`$ on the partition by integrating the Fejér kernel at $\lfloor K/2\rfloor$ against $\rho$. Cauchy–Schwarz gives the assertion. By (14) at the link the additional discard then loses $o(1/K)$ pairs. A sufficiently large fixed $C$ retains a positive lower bound after multiplication by $K$, as otherwise one could choose a subsequence of failures with thresholds tending to infinity.

Consequently, writing $m=d/K$, we have a sublist of $q\asymp d$ distinct conjugates with

* absolute log radii at most $w$,
* at most $O(m)$ arguments in every arc of length $1/K$,
* a partition into groups of angular diameter at most $w$, of sizes $`b_i`$ with $`S=\sum_i b_i^2\asymp dm`$.

Indeed partition into $\lceil 1/w\rceil$ equal arcs. The $\gg d^2/K$ ordered pairs just obtained can meet only a bounded number of neighboring arcs per first arc. By $2ab\le a^2+b^2$ they give $S\gg dm$, and the occupancy bound gives $S\ll qm$. The constants can depend only on $A,\lambda$ by the same subsequence arguments with the intermediate exponents fixed in terms of these two parameters.

In the equality case we can instead use [the groups of actual conjugates](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#clusters-of-the-actual-conjugates) with any fixed exponent between $`\lambda_0`$ and $4$. Keep the specified group in each good arc and discard roots of absolute log radius above $w$. This loses $o(d)$ roots, and the group diameters are eventually at most $w$. Thus

~~~math
                       S=(1+o(1))dm .                                \tag{5}
~~~

## Damping the selected power rows

Let $`z_1,\ldots,z_q`$ be the retained conjugates. Write $`v_j=(z_i^j)_{i=1}^q`$ and

~~~math
        G_n=\sum_{0\le j\lt n}v_jv_j^*,\qquad
        G(t)=\sum_{j\ge0}e^{-tj}v_jv_j^* .
~~~

For sufficiently large constants $T,D$ depending only on the occupancy bound we claim

~~~math
  \tfrac12 G(t)\preceq G_n\preceq e^{Tm}G(t),
           \qquad t=Tm/n,\qquad Dd\le n\le m/w.                     \tag{6}
~~~

Here $4w\le t\le1$ and the upper bound follows by comparison of weights. To prove the other direction, put $`a_i=e^{-t/2}z_i`$ and use arbitrary complex coefficients in

~~~math
     f(z)=\sum_i\frac{c_i}{1-a_i z},\qquad
     B(z)=\prod_i\frac{z-\overline{a_i}}{1-a_i z} .
~~~

On the circle the function $`h(z)=B(z)\bar z\,\overline{f(z)}`$ extends analytically across the closed disk, by cancellation of each numerator factor against the corresponding denominator in the conjugate. Write $`\mathcal D=-\mathrm i\,d/d\theta`$ at $z=e^{\mathrm i\theta}$. Differentiating and integrating with normalized measure yields

~~~math
   \sum_{j\ge0}j(|h_j|^2+|f_j|^2)
        =\int\left(\sum_i\frac{1-|a_i|^2}{|z-\overline{a_i}|^2}-1\right)|f|^2 ,
~~~

where subscripts denote Taylor coefficients. Indeed $\mathcal D B/B$ is the displayed sum of Poisson kernels and $\mathcal D\overline f=-\overline{\mathcal D f}$. Each kernel is bounded by $O(t/(t^2+x^2))$ at angular distance $x$ in turns from its center. By occupancy their sum is at most

~~~math
          C_1 m\left(1/t+\sum_{j\ge1}\frac{t}{t^2+(j/K)^2}\right)
                \le C_2 m(1/t+K)\le n/2
~~~

on taking $T,D$ large. Thus $`\sum_{j\ge n}|f_j|^2\le\|f\|_2^2/2`$. This proves (6) on every quadratic form.

For $Dd\le n\le N\le m/w$ we deduce

~~~math
       \frac12\ln\frac{\det G_N}{\det G_n}
              \ge \frac S2\ln(N/n)-O(S).                            \tag{7}
~~~

In fact Cauchy's determinant identity gives

~~~math
   \det G(t)=
     \frac{e^{-t q(q-1)/2}\prod_{i\lt j}|z_i-z_j|^2}
               {\prod_{i,j}|1-e^{-t}z_i\overline{z_j}|} .
~~~

Use $t=Tm/n$, $t'=Tm/N$. For $`z_i\overline{z_j}=e^{b+\mathrm i\theta}`$ the ratio of denominator factors at $t,t'$ is

~~~math
       e^{-(t-t')/2}
       \left(\frac{\cosh(t-b)-\cos\theta}
                   {\cosh(t'-b)-\cos\theta}\right)^{1/2}.
~~~

The square root is at least one because $`|b|\le2w\le t'/2`$. Within a group it is $\gg t/t'=N/n$ since $`|\theta|\le 2\pi w`$ for a suitable representative. There are $S$ such ordered pairs. The scalar exponentials together with the numerator contribute $e^{-(t-t')q/2}$ to the determinant ratio. Passing back by (6) costs $O(qm)=O(S)$ in the logarithm, proving (7).

## Entropy at short widths

Let $`r_j`$ be half the log Gram determinant increment for the first $j$ power-basis columns, using $`r_j=\infty`$ for $j\le d$. Equivalently $`1-e^{-2r_j}`$ is the squared projection of the last coordinate vector onto the row space. This follows by rank-one deletion. At a step with no rank increase, take both determinants on the common column span, even if that span is proper. The projection is the maximum squared last coordinate of a unit row in the span. Dropping the first position in a row of powers gives a row in the preceding span, so $`r_j`$ is nonincreasing. Each selected conjugate row belongs to the complexified full span. Applying the projection formula also to the selected rows and summing gives

~~~math
     \sum_{j=n+1}^N r_j\ge \frac S2\ln(N/n)-O(S)
                                 \qquad (Dd\le n\le N\le m/w).       \tag{8}
~~~

Taking $N=B n$ for a sufficiently large fixed integer $B$ shows $`r_n\gg S/n`$ whenever $Dd\le n\le m/(Bw)$. Monotonicity extends this bound to every shorter length, with a change of constant for $`d<n<Dd`$. Since $`m/w=d Z^{\lambda_0}`$ and $`\lambda_0>\lambda`$, eventually

~~~math
                    r_N\gg dZ/N \qquad(1\le N\le d Z^\lambda).
~~~

We record a collision estimate when $`r_N`$ is large. For any subset of $k$ positions through width $N$, use the selected integer power-basis columns $`p_j`$ in increasing order. Every projection at insertion is at least its original value by restriction to fewer columns. Thus each Gram increment is at least $`r_N`$, with infinity at a rank increase. On the torus of the power basis bound the collision probability by

~~~math
       \int\prod_j g(p_j^{\mathsf T}y)\,dy,\qquad
        g(x)=\cos^2(\pi x)+\eta,\qquad 0<\eta\le1 .
~~~

This follows by Fourier inversion. We have $`(\ln g)''\ge-C_3/\eta`$ since $`|g''|\ll1`$ and $(g')^2\ll g$. At an insertion $p$, take a real direction $v$ minimizing $`a=\sum_{j\text{ earlier}}(p_j^{\mathsf T}v)^2`$ subject to $p^{\mathsf T}v=1$. By the determinant lemma and Cauchy–Schwarz,

~~~math
                a\le (e^{2r_N}-1)^{-1},
~~~

with zero at a rank increase. As in the [one-dimensional comparison](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison), average the preceding product on $y=z+xv$ over Haar probability on the full kernel $p^{\mathsf T}z=0$ on the torus. This gives an even density $f(x)$ of the new phase, up to normalization. Multiplying by $`e^{C_3 a x^2/(2\eta)}`$ makes each integrand log convex in $x$ and hence makes the average convex. The resulting even function is nondecreasing in $`|x|`$. Since $g$ decreases in $`|x|`$ on $[-1/2,1/2]$, its average against the normalized density is at most its average under the weight $`e^{-C_3 a x^2/(2\eta)}`$ by opposite monotonicity. In particular the integral ratio is at most

~~~math
               (1/2+\eta)\exp(C_3 a/(8\eta)).
~~~

For $`r_N\ge1`$ choose $`\eta=e^{-r_N}`$, giving at most $`1/2+O(e^{-r_N})`$ at every insertion. For infinite $`r_N`$ use independence of the columns. Thus the negative log collision probability is at least $`k(\ln2-O(e^{-r_N}))`$, also valid trivially for $`r_N<1`$ after increasing the constant. This proves the second assertion of (2). For the first, use the second up to a sufficiently small constant times $dZ$, then monotonicity of collision entropy under independent addition.

## Retaining the logarithm at longer widths

Assume $\lambda>1$ and $N\le dZ^\lambda$. For $N\ge S$ we claim

~~~math
                         u_N\ge\frac S2\ln(N/S)-O(S).                \tag{9}
~~~

The [truncated Gaussian bound (2)–(3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) gives $`u_N\ge\sum_{j\le N}\Phi_{\pi^2}(r_j)`$ where $`\Phi_{\pi^2}`$ is increasing with $`\Phi_{\pi^2}(r)=r-o(r^2)`$ as $r\downarrow0$. In particular for a small fixed $b>0$ it dominates $`b^{-1}\int_0^b\min(r,a)\,da`$, which equals $r-r^2/(2b)$ up to $b$ and $b/2$ thereafter.

For $`0<a\le b`$ let $n$ be the larger of $S$ and the number of $`r_j>a`$ through $N$. Eventually $S\ge Dd$. By monotonicity and (8),

~~~math
  \sum_{j\le N}\min(r_j,a)
      \ge (n-S)a+\frac S2\ln(N/n)-O(S)
      \ge \frac S2\ln(N/S)-O\big(S(1+\ln(1/a))\big).
~~~

The last step minimizes in $n/S\ge1$. Integrating proves (9), and (2) supplies (3) when the logarithm stays bounded.

Under angular equality, (5) gives $S\sim\gamma dZ$, proving the first line of (4). For the second take $n=\lfloor d Z^\lambda\rfloor$, so $nH=o(dZL)$ for fixed $`\lambda<4`$. Apply [preservation of the earlier support (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) to obtain $`\ln Y_N\ge(N-n)H+u_n-d\ln64`$ for $N\ge dZ^4$. Let $\lambda$ increase to $4$ after taking the lower limit. This proves (4).
