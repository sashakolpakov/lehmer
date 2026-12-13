# How many Fourier frequencies align at the selected prime multiplier?

For a prime $p$, a nonzero multiplier $x$, and $h\in\mathbb F_p$, put
```math
 C_n(h)=\frac1n\sum_{j=0}^{n-1} e^{2\pi i h x^j/p},\qquad
 A_\eta=\{h:|C_n(h)|\ge1-\eta\},\qquad
 B_{n,m}(\eta)=\bigcap_{j=0}^{m-n}x^{-j} A_\eta\quad(m\ge n).
```
Each window can align around its own angle. At the selected prime and multiplier let $\alpha$ denote a native unit lifting the short minimizer, $d$ its degree, and $H=\log M(\alpha)$. Its degree satisfies $d\le\log n$, its height parameter satisfies $H\le(25/44)\log2$, and $\log p=n\log2+O(1)$. Fix $0<\epsilon<1$ and $J>0$. Uniformly for $n\le m$, $mH\le(1-\epsilon)\log p$, and $n^{-J}\le\eta\le1/2$, one has
```math
 \begin{aligned}
 -mH-O_{J,\epsilon}((\log n)^2)
 &\le \log \frac{|B_{n,m}(\eta)|}p
 \\ &\le -mH\,[1-O(\eta(1+\log(1/\eta)))]
                +O_{J,\epsilon}((\log n)^2).
 \end{aligned} \tag{1}
```
The constant multiplying the angular error is absolute. In particular for $0<\epsilon<1/3$, $m=\lfloor(1-\epsilon)\log p/H\rfloor$, and $\eta=n^{-J}$, the number of frequencies meeting **every** shifted alignment test is $p^{\epsilon+o(1)}$. At one window the same estimate measures $H$ from the almost-aligned count, including along moving sources. It leaves the possibility $H\to0$ open. [The selected prime and its unit](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width) · [Why the angular count controls the matched trace](the-eigenvalue-distribution-for-one-choice-from-each-random-pair.md#where-the-missing-mass-can-occur)

## A finite-width radial Laplace bound

The estimates below apply at any reduction of any nontorsion unit with $0<H\le\log2$. Let $L$ be a positive integer with $L^d e^{(m-1)H}<p$. Set $`\delta_L(s)=\Pr(\mathop{\mathrm{Poisson}}(s)>L)`$ and
```math
 a(H)=\max_{r\ge1,\ r\in\mathbb Z}8rH e^{-2rH}\ge2\log2 .
```
At one window and every $t\ge0$,
```math
 \mathbb E_h e^{-tn(1-|C_n(h)|)}
 \le C\sqrt{1+tn}\left\{\exp[-nH(1-C_0 e^{-a(H)t/H})]+\delta_L(nt)\right\}.
                                                                         \tag{2}
```
Here one may take $m=n$ in the condition on $L$. More generally let $b=\lceil m/n\rceil$. Then
```math
 \frac{|B_{n,m}(\eta)|}p
 \le (C\sqrt{1+tn})^b e^{tbn\eta}
       \left\{\exp[-mH(1-C_0 e^{-a(H)t/H})]+\delta_L(mt)\right\}.       \tag{3}
```

To prove this, write $Z_{m,\alpha}(t)$ for the native Haar mean of $\exp[-t\sum_{j<m}(1-\cos(2\pi\theta_j))]$, with $\theta_j$ the phase at $\alpha^j$. This is the return probability of a sum with independent signed Poisson digits. At each site use a Poisson number of jumps of mean $t$ and give each jump a fair sign. The sums from disjoint windows are independent, and separate returns at each give a return on the union. The law of a return is unchanged by an invertible common dilation. Thus $\log Z_{m,\alpha}(t)$ is superadditive in $m$ and at every width is at most $m\Psi_\alpha(t)$, where $\Psi$ is its limiting normalized logarithm. The uniform native pressure estimate gives $\Psi_\alpha(t)\le-H+C_0H e^{-a(H)t/H}$. [Native pressure bound, equation (6)](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#a-relative-error-bound-independent-of-the-degree)

The corresponding prime-field return probability is at most $Z_{m,\alpha}(t)+\delta_L(mt)$. Indeed the total number of jumps is Poisson of mean $mt$. On the event that it is at most $L$, a prime return lifts by the norm bound $|N(c(\alpha))|\le L^d e^{(m-1)H}$. Inserting any prescribed rotation of the cosine at any site multiplies each signed Poisson configuration by a unit complex number, while the prime return condition stays the same. The triangle inequality bounds every such rotated Laplace integral by the same unrotated one.

With $`I_0(u)=(2\pi)^{-1}\int_{-\pi}^\pi e^{u\cos v}\,dv`$ one has $I_0(u)\ge e^u/(C\sqrt{1+u})$, by integrating $|v|\le1/\sqrt{1+u}$. Integrating the rotated kernel over a common angle proves (2). For (3), cut the $m$ sites into $b$ successive pieces of length at most $n$, using full windows except possibly the final piece. Each piece lies in an observed $n$-window, using the last measured window for the residual. On $B_{n,m}(\eta)$ each such window admits an angle for which its total cosine defect is at most $n\eta$. The defect on its piece is no greater since each term is nonnegative. Optimizing the angle on each piece leaves a combined defect of at most $bn\eta$. Integrate the angles of the pieces separately and apply the same Bessel inequality on each. The joint rotated integral still has the full $m$-site upper bound, giving (3).

## A lower bound from the same run of powers

Let $u_i\in\mathbb Z^d$ be the coordinate vector of $\alpha^i$ in the integral basis $1,\alpha,\ldots,\alpha^{d-1}$ of the order $\mathbb Z[\alpha]$. Assume $m\ge d$. The finite-field characters form a subgroup of the native character torus. For $G=\sum_{i<m}u_i u_i^{\mathsf T}$ and $\Delta=\sqrt{\det G}$,
```math
              G\succeq I,\qquad \Delta\le m^{d/2}e^{(m-1)H}.           \tag{4}
```
For the determinant, apply the square Vandermonde matrix of the embeddings to the power coordinates. Its absolute determinant is the square root of the nonzero absolute discriminant, hence at least one. Each resulting row has Euclidean norm at most $\sqrt m\max(1,|\sigma\alpha|)^{m-1}$. Hadamard's inequality for the row Gram determinant gives (4).

Give the torus the quotient distance from $`\|v\|_G=\sqrt{v^{\mathsf T}Gv}`$. A ball of radius $r/2$ for $r\le1/4$ has Haar measure $v_d(r/2)^d/\Delta$, where $v_d$ is the volume of the Euclidean unit ball in dimension $d$. The integrality of the first $d$ powers gives $G\succeq I$, so these balls embed in the torus. A maximal $r$-separated subset of the prime subgroup has at most the reciprocal of this measure in elements. Its $r$-balls cover the subgroup and each contains the same number of subgroup elements. With $r=\min(1/4,\sqrt{n\eta}/(2\pi))$, every subgroup element of the $r$-ball around zero has total cosine defect on **all** $m$ sites at most $2\pi^2 r^2\le n\eta$. It meets every window test. Using $v_d\ge(2/\sqrt d)^d$ from an inscribed cube gives
```math
     \frac{|B_{n,m}(\eta)|}p\ge
           e^{-(m-1)H}\left(\frac{c\min(1,\sqrt{n\eta})}{\sqrt{dm}}\right)^d .
                                                                         \tag{5}
```

For (1), the house bound gives $H\ge(\log 2)/(4d)$, so $m=O(n\log n)$ on the selected family. Take $L=\lfloor\exp(\epsilon\log p/(2d))\rfloor$ and $t=H\log(1/\eta)/a(H)$. This $L$ grows faster than any fixed power of $n$ and meets the norm condition. Since $t=O_J(\log n)$, the Poisson tail is smaller than $e^{-n^2}$ for large $n$, by $(e mt/L)^L$. In (3) use $bn< m+n\le2m$ and $e^{-a(H)t/H}=\eta$. The prefactor costs $O_J((1+m/n)\log n)$. The loss in (5) is $O_J(d\log n)$. These give (1). In (2) and (3) the same norm cutoff still makes the Poisson tail smaller than $e^{-n^2}$ at any prescribed polynomial tilt $t\le n^A$. [Dimitrov's house bound](https://annals.math.princeton.edu/articles/22975)

At every fixed nontorsion source with $H<\log2$ the rate of the single free-angle test is exactly the known centered rate. Specifically, at natural width and any fixed $0<\eta<1$,
```math
       -\lim_{p\to\infty}\frac1n\log \frac{|A_\eta|}{p}=I_P(1-\eta).
```
The centered event $\Re C_n\ge1-\eta$ is contained in $A_\eta$ and has that rate. In the proof of (2), keep $e^{n\Psi_\alpha(t)}$ in place of its explicit upper bound. For each fixed $t$ the angular prefactor is subexponential and the Poisson tail negligible. Exponential Markov followed by optimization gives the reverse rate inequality, since $I_P(1-\eta)=\sup_{t\ge0}[-\Psi_\alpha(t)-t\eta]$ by the entropy variational formula and convex duality. [Centered count and variational rate](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md)

## How long one nonzero frequency can keep returning

At the selected inputs set $m_0=\lfloor(\log p-4d\log n)/H\rfloor$. For large $n$ this is at least $n$. With $\eta=1/n$ one has
```math
                         |B_{n,m_0}(1/n)|\le n^{C d}                   \tag{6}
```
for an absolute $C$. Indeed take $L=\lfloor n^3\rfloor$, for which $L^d e^{(m_0-1)H}<p$. Use $t=H\log n/a(H)$ again. The error from the Poisson tail is negligible after multiplying by $p$ and the prefactors in (3). The loss from the angular and pressure terms is $O(\log n)$ since $m_0H=O(n)$, and the block prefactor costs $O((\log n)/H)=O(d\log n)$. Finally $\log p-m_0H=O(d\log n)$. More generally, for $1/n\le\eta\le1/2$, the same computation gives
```math
                |B_{n,m_0}(\eta)|\le
                     n^{C d}p^{C\eta(1+\log(1/\eta))}.
```

If the tests at $h,xh,\ldots,x^{R-1}h$ all pass and $h\ne0$, the initial $R-(m_0-n)$ starts each lie in $B_{n,m_0}(\eta)$ whenever this number is positive. They are distinct until the multiplicative order of $x$ is reached. That order is greater than $\sqrt p/\log n$, whereas $n^{Cd}=p^{o(1)}$. Thus at $\eta=1/n$ every such run has length at most $m_0+n^{Cd}$. For all sufficiently small fixed $\eta$ the bound with the additional power of $p$ applies in the same way. This controls individual nonzero frequencies even after the count of runs at the full-width threshold has dropped to $p^{o(1)}$.

## Additive energy under successive multiplicative shifts

For $|j|\le n\eta$ one has $x^j A_\eta\subset A_{3\eta}$ since replacing the endpoints of the power interval changes $C_n$ by at most $2|j|/n$. Also $\sqrt{2(1-|C_n(h)|)}$ is the least root-mean-square distance of the phase list at $h$ to a constant unit phase. Multiplying two such lists and using the triangle inequality shows that this function is subadditive in $h$. Hence
```math
        A_\eta+x^j A_\eta\subseteq A_{(1+\sqrt3)^2\eta}.
```
For fixed $J>0$, $n^{-J}\le\eta\le1/(2(1+\sqrt3)^2)$, (1) at $m=n$ implies, simultaneously over these shifts,
```math
 \begin{aligned}
 \log\frac{|A_\eta+x^j A_\eta|}{|A_\eta|}
       &\le C nH\eta(1+\log(1/\eta))+O_J((\log n)^2),
 \\ E(A_\eta,x^j A_\eta)&\ge |A_\eta|^3
        \exp[-C nH\eta(1+\log(1/\eta))-O_J((\log n)^2)] .
 \end{aligned}
```
Here additive energy counts ordered quadruples with equal sums. The second bound is Cauchy–Schwarz applied to the representation counts. Thus a large additive energy of successive shifts is compatible with every fixed small Mahler measure as well as with the estimates at the moving minimizers. To deduce a uniform Mahler gap from the density of these frequencies would require an absolute positive rate independent of $H$.
