# Algebraic dilation equations for the dyadic score differences

Let $G_m$ be the minimum of $2^{\deg P}\|P^{[m]}\|_1$ over the minimal polynomials of nontorsion algebraic units. Here $P^{[m]}$ raises the roots to their $m$th powers with multiplicity. Put $H=\inf_P\ln M(P)$, with $M(P)$ the Mahler measure, and set

~~~math
 a_h=\frac{\ln G_{64\cdot2^h}}{64\cdot2^h},\qquad
 b_h=\frac1{\lceil1/a_h\rceil}\qquad(h\ge0).
~~~

For either $s=a$ or $s=b$ consider two generating functions. The first records the decrease at each boundary, starting at $h=1$. The second is the Catalan series of the original dyadic blocks.

~~~math
 J_s(z)=\sum_{h\ge1}(s_{h-1}-s_h)z^{2^h},\qquad
 \Phi_s(z)=\sum_{m\ge1}s_{\lfloor\log_2m\rfloor}w_m z^m,\qquad
 w_m=\frac1{4^m m}\binom{2m-2}{m-1}.
~~~

**If $H=0$, all dyadic dilates of $J_s$ are algebraically independent over $\mathbb C(z)$. The same holds for all dyadic dilates of $\Phi_s$.** Thus for either choice of scores, a single nonzero polynomial relation of any degree among finitely many of $\Phi_s(z),\Phi_s(z^2),\Phi_s(z^4),\ldots$ would prove a positive gap. For the rounded scores the converse holds as well, for both generating functions. The analogous assertion for the unrounded scores is a sufficient condition. Existence of such a relation for the arithmetic minima remains open.

There is also a criterion in the modular parameter itself. For $F_s(\tau)=\Phi_s(4W(\tau))$ in the level-eight parametrization, a polynomial relation between $F_s(\tau)$ and $F_s(2\tau)$ would prove $H>0$. The same holds for any finite collection of distinct Hecke branches. For the rounded scores, a relation between the first two functions is equivalent to $H>0$. The proof uses the theta product below, since squaring $z$ and doubling $\tau$ give different changes of coordinate. These criteria concern the unrestricted minimum. The benchmark indicator alone gives an algebraic Catalan series both when the benchmark persists and when it loses at a finite width. [Level-eight parametrization and benchmark indicator](a-level-eight-modular-function-for-the-dyadic-first-drop.md#the-dyadic-coefficients)

## Extracting a recurrence from any polynomial relation

For any complex sequence $u_h$, $h\ge1$, let $L(z)=\sum_{h\ge1}u_hz^{2^h}$ as a formal power series. Its dyadic dilates are algebraically dependent over $\mathbb C(z)$ exactly when $u_h$ eventually satisfies a nontrivial linear recurrence with constant coefficients.

Indeed a recurrence $\sum_{j=0}^r c_j u_{h-j}=0$ for all large $h$ makes $\sum_{j=0}^r c_j L(z^{2^j})$ a polynomial in $z$. Conversely, clear the denominators of an algebraic relation and let $D\ge1$ be its largest total degree in the series variables $Y_0,\ldots,Y_r$. In the homogeneous part of degree $D$, choose a coefficient of $z^t$ giving a nonzero homogeneous polynomial $P(Y_0,\ldots,Y_r)$. Write $\mathcal P$ for its symmetric $D$-linear polarization, normalized by $\mathcal P(v,\ldots,v)=P(v)$.

Choose distinct integers $h_1,\ldots,h_D$ with their minimum sufficiently large, put $N=\sum_{i=1}^D2^{h_i}$ and $v_h=(u_h,\ldots,u_{h-r})$. The coefficient of $z^{N+t}$ in the relation is exactly

~~~math
                         D!\,\mathcal P(v_{h_1},\ldots,v_{h_D}).
~~~

To check the extraction, a coefficient shift $t'\ne t$ asks for a sum of at most $D$ powers of two equal to $N+t-t'$. Adding a bounded positive number to $N$ adds at least one low binary digit. Subtracting a bounded positive number creates arbitrarily many low binary digits as $\min h_i$ increases. Both cases require more than $D$ summands. At $t'=t$, the $D$ nonzero binary digits of $N$ require exactly $D$ summands and leave no room for a carry. Assigning the sites to the factors in all orders yields the stated polarization.

If every sufficiently late tail of the $v_h$ spans $\mathbb C^{r+1}$, multilinearity now forces $\mathcal P=0$. Fix $D-1$ distinct late sites and vary the last site over an arbitrarily late tail. This allows the last slot to be arbitrary. Repeat one slot at a time. This contradicts $P\ne0$, so some tail lies in a proper linear subspace. A nonzero linear functional annihilating it gives the recurrence.

## Applying the extraction to the arithmetic weights

The inequalities for the scores give $a_h\downarrow H$ and $a_h/(1+a_h)\le b_h\le a_h$. When $H=0$, either choice satisfies

~~~math
 s_h\ \ge\ (c_0-o(1))\left(\frac{\ln h}{h}\right)^3,\qquad
 c_0=\frac{9}{4(\ln2)^3}.
~~~

The factor $64$ shifts the dyadic index by six and preserves this constant. The differences $\delta_h=s_{h-1}-s_h$ are nonnegative and summable. A summable constant-coefficient recurrence decays exponentially. Indeed its ordinary generating function is rational and bounded in the open unit disk by absolute summability, so after cancellation it has no pole on the closed disk. Exponential decay of $\delta_h$ would also give exponential decay of $s_h=\sum_{j>h}\delta_j$ if $H=0$. The lower bound above rules this out and proves the assertion about $J_s$. [Degree-height lower bound in the dyadic variable](the-dyadic-local-factor-of-the-unthresholded-score-series.md#why-the-dyadic-coefficients-detect-the-singularity)

The normalization also gives $\limsup_{h\to\infty}h^4\delta_h/(\ln h)^3\ge3c_0$ under $H=0$, because $\sum_{j>h}(\ln j)^3/j^4\sim(\ln h)^3/(3h^3)$. The factor three is sharp given just the displayed lower envelope. A sequence equal to $c_0(\ln h/h)^3$ for large $h$ realizes it. Sharpness for the arithmetic scores is unknown.

The curvature of the actual Catalan series has the same sparse support. With $m=2^h$ one has

~~~math
 K_s(z)=z^2\bigl(\Phi_s'(z)/2-(1-z)\Phi_s''(z)\bigr)
       =\sum_{h\ge1} A_h z^{2^h},\qquad
 A_h=(m-1)(m-3/2)w_{m-1}\delta_h.
~~~

This follows by taking coefficients and using $(m+1)w_{m+1}=(m-1/2)w_m$. Stirling's formula gives $2^{-h/2}A_h=(1+O(2^{-h}))\delta_h/(4\sqrt\pi)$. A constant-coefficient recurrence for $A_h$ would induce one for the summable sequence $2^{-h/2}A_h$. Its exponential decay would again contradict the lower envelope. The extraction therefore proves algebraic independence of the dilates of $K_s$. [Exact curvature coefficients](the-integral-of-the-catalan-score-curvature-at-the-level-eight-cusp.md#cancellation-of-the-slope)

Suppose that the dilates $F_j=\Phi_s(z^{2^j})$ satisfy an algebraic relation. Choose the smallest $r$ for which $F_0,\ldots,F_r$ are dependent. Then $F_r$ is algebraic over $\mathbb C(z,F_0,\ldots,F_{r-1})$, and substituting $z\mapsto z^{2^i}$ and inducting makes every $F_j$ algebraic over this same field. For $r=0$ the field is $\mathbb C(z)$. Implicit differentiation of a separable minimal equation shows that all $F_j,F_j',F_j''$ are algebraic over the field obtained by adjoining $F_i,F_i',F_i''$ for $0\le i<r$ to $\mathbb C(z)$. For the second derivative one differentiates the first identity once more. This field has transcendence degree at most $3r$ over $\mathbb C(z)$. By the chain rule, every $K_s(z^{2^j})$ is rational in $z,F_j',F_j''$, so these curvature dilates would be algebraically dependent. This proves the assertion for $\Phi_s$.

When $H>0$ the nondecreasing integers $\lceil1/a_h\rceil$ are bounded, hence eventually constant. Write $b_\infty$ for the eventual value of $b_h$. Then $J_b$ is a polynomial and $\Phi_b(z)=b_\infty(1-\sqrt{1-z})/2+Q(z)$ for a polynomial $Q\in\mathbb Q[z]$, as claimed.

## Functional equations on the level-eight modular curve

Put $q=e^{2\pi i\tau}$, $\vartheta(q)=\sum_{m\in\mathbb Z}q^{m^2}$ and

~~~math
 Z(q)=1-\left(\frac{\vartheta(q^2)}{\vartheta(q)}\right)^2
      =4W(\tau),\qquad F_s(\tau)=\Phi_s(Z(q)).
~~~

These functions $F_s$ are initially defined at sufficiently large imaginary part. Fix finitely many pairs $(c_j,t_j)$ with $c_j>0$, $t_j\in\mathbb R$, distinct after identifying offsets that differ by an integer at equal slope. If $H=0$, the functions $F_s(c_j\tau+t_j)$ are algebraically independent even over the field of globally meromorphic functions of $\tau$ on the upper half-plane. For $s=b$ and $H>0$, any two such functions with rational parameters are algebraically dependent over $\mathbb C$. This includes distinct branches $(a\tau+b)/d$ of the usual Hecke correspondence, with $a,d$ positive integers.

To prove independence, use Jacobi's product

~~~math
 \vartheta(-q)=\prod_{m\ge1}(1-q^{2m})(1-q^{2m-1})^2.
~~~

It follows that $B(q)=-Z(-q)=(\vartheta(q^2)/\vartheta(-q))^2-1$ has nonnegative coefficients and has positive coefficients at powers one and two. It increases strictly from zero to infinity for $0<q<1$. The divergent limit follows already from the factor $(1-q)^{-4}$ in the squared reciprocal product, with the remaining factors at least one on this interval. There is a unique $0<q_*<1$ with $B(q_*)=1$, and $B'(q_*)>0$. Thus $Z(-q_*)=-1$ and $Z'(-q_*)\ne0$. On $|q|=q_*$ all other points have $|Z(q)|<1$ by strict triangle inequality, since equality requires the positive first and second terms of $B(-q)$ to have the same argument. Throughout $|q|<q_*$ one has $|Z(q)|<1$. [Jacobi's theta product at zero](https://dlmf.nist.gov/20.4.E5)

Suppose a relation exists, and choose a dependent subfamily of smallest cardinality. Pick a member of this subfamily with smallest slope $c_0$, having offset $t_0$. Choose $\tau_*$ so that $c_0\Re\tau_*+t_0=1/2$ and $\Im\tau_*=-\ln(q_*)/(2\pi c_0)$. The argument $Z$ for that member equals $-1$ and is a local coordinate there. Every other member still has its argument strictly inside the unit disk. This follows from smaller nome modulus at larger slope, and from strict angular inequality at equal slope. All the functions are defined along the vertical line above $\tau_*$.

The other members are algebraically independent by minimality. A separable minimal polynomial for the selected member over their function field has coefficients meromorphic on a neighborhood of $\tau_*$. Its leading coefficient and discriminant are nonzero as germs, since they are nonzero on the connected region reached from above. Their zeros and poles are isolated. Choose a nearby point on the preimage of $|Z|=1$ outside those exceptional points. The simple analytic branches of the polynomial there extend the selected member from the interior side. In the local coordinate this continues $\Phi_s$ across an arc of the unit circle, contrary to its natural boundary under $H=0$. [Natural boundary for the arithmetic scores](modularity-and-curvature-at-minus-one-for-the-dyadic-scores.md#the-natural-boundary-in-the-gapless-case)

For the converse the rounded function under $H>0$ is $b_\infty V(\tau)+Q(4W(\tau))$, since $(1-\sqrt{1-4W})/2=V$ at the Fourier cusp. It is a meromorphic function on $X_1(8)$. Every finite collection of its rational affine translates is meromorphic on a common compact modular curve. Indeed the preimages of $\Gamma_1(8)$ under conjugation by the corresponding rational matrices contain a common principal congruence subgroup after clearing denominators, and these matrices carry rational cusps to rational cusps. The function field of this curve has transcendence degree one. This proves the claimed dependence without prescribing the degree or coefficients of the equation. [Meromorphic extension at level eight](a-level-eight-modular-function-for-the-dyadic-first-drop.md#a-fixed-modular-curve-and-two-cusp-values)
