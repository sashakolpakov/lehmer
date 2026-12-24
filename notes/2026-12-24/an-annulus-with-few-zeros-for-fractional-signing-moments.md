# An annulus with few zeros for fractional signing moments

## The polynomials and their zeros

Take an odd $n$-bit prime $p$ and a residue $x$ of order at least $n$. Write $S$ for the natural logarithm of the number of distinct binary sums on $1,x,\ldots,x^{n-1}$. For $I\subseteq [0,n)\cap\mathbb Z$ let

~~~math
 w_I=2^{-|I|}
  \#\left\{\sigma\in\{-1,1\}^I:
       \sum_{i\in I}\sigma_i=0,\quad
       \sum_{i\in I}\sigma_i x^i=0\bmod p\right\}.
~~~

Use $`w_\varnothing=1`$, $0^0=0$ and, for $`0\le h<1`$,

~~~math
      F_h(v)=\sum_I w_I^h v^{|I|}=\prod_{j=1}^n(1-v\xi_{h,j}),
      \qquad b=1/\ln2,\qquad a=2^{h-1}b.
~~~

Pad the reciprocal root list with zeros to length $n$. In particular $`F_0`$ counts each signable subset once. We study its zeros at the scale where the [annular estimates](the-rank-from-the-roots-of-the-signable-set-polynomial.md#counting-each-support-once) change behavior.

**Theorem.** If uniform exponential growth fails, there is one sequence of inputs with $S\to\infty$, $g=S/n\to0$, on which all the following assertions hold for every fixed $`0\le h<1`$. For every fixed $`a<c<b`$,

~~~math
 \boxed{\begin{aligned}
    \frac1S\#\{j:g|\xi_{h,j}|>1/c\}&\longrightarrow b,
    \\ \frac1S\sum_{g|\xi_{h,j}|>1/c}
                         \ln(g|\xi_{h,j}|)&\longrightarrow b(1-\ln b)-h.
 \end{aligned}}                                                       \tag{1}
~~~

The same holds with a weak inequality. Thus at $h=0$, every closed subannulus of $`\ln2<g|\xi|<2\ln2`$ contains $o(S)$ roots. Outside any fixed cut in this annulus there are $`(1+o(1))\log_2(e^S)`$ roots with geometric mean scaled radius tending to $\mathrm e\ln2$. The conclusion allows exceptional zeros inside the annulus.

For any fixed angle $\theta$, and any compact interval $K\subset(a,b)$, we have

~~~math
 \boxed{\displaystyle
    \frac{\ln|F_h(gc e^{\mathrm i\theta})|}{S}
       \ \longrightarrow\ b(1+\ln(c/b))-h
                   \quad\text{in } L^1(K,dc).}                        \tag{2}
~~~

In particular at the imaginary axis, alternating signs preserve the full exponential rate on this interval in the indicated sense. The [Walsh norm test](a-walsh-norm-of-signable-sets-on-a-sparse-sample.md#one-test-on-the-binary-cube) uses this fact.

## Coefficients and the positive axis

Use the [long reductions under failure of growth](../2026-12-22/what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs). They preserve the whole binary partition at nontorsion units of degree $d$ and log Mahler measure $H\to0$, with

~~~math
         S\sim nH,\qquad d\ln(6n)=o(nH).
~~~

Balanced signed equalities are binary equalities on disjoint sets. We can therefore use the coefficient estimates at the unit. Let $`\mathbb E_k`$ average over uniform $k$-sets. For even $k$ with $k/S\to y\in(0,\infty)$,

~~~math
 \frac1S\ln\mathbb E_k w_I^h\ \longrightarrow
 \ f_h(y)=
 \begin{cases}
     y(\ln y-1+(1-h)\ln2) &0\lt y\le1,
     \\ -1+(1-h)y\ln2 &1\le y\le b,
     \\ -h &b\le y .
 \end{cases}                                                        \tag{3}
~~~

For $y>1$ this is the [entropy calculation for successful signings](../2026-12-20/counting-signable-sets-between-the-first-two-moment-thresholds.md#statement), including its last paragraph. For $`0<y\le1`$ use the [first two moments](../2026-12-20/the-rarest-even-size-and-the-value-of-the-return-polynomial.md#two-polynomials). Their respective log rates are $y(\ln y-1)$ and $y(\ln(y/2)-1)$. Log convexity between orders $h,1,2$ gives the lower bound in (3), and $`w_I^h\le 2^{(1-h)k} w_I`$ gives the upper bound. This also covers $h=0$ with our convention.

Stirling's formula now shows that a term of index $k$ in $`F_h(gc)`$ has log rate

~~~math
              y(1+\ln(c/y))+f_h(y).
~~~

If $k/S\to0$ the upper rate is at most zero, and if $k/S\to\infty$ it tends to minus infinity by $(\mathrm e cS/k)^k$. Odd coefficients vanish. Since $\ln(n+1)=o(S)$, taking the maximum, including the constant term, gives

~~~math
 \frac1S\ln F_h(gc)\longrightarrow P_h(c)=
 \begin{cases}
    0 & 0\le c\le 2^{h-1},
    \\ 2^{1-h}c-1 &2^{h-1}\le c\le a,
    \\ b(1+\ln(c/b))-h &a\le c\le b,
    \\ c-h &c\ge b .
 \end{cases}                                                       \tag{4}
~~~

For instance on the three positive $y$ intervals in (3), the derivatives of the rate in $y$ are $\ln(2^{1-h}c)$, $\ln(2^{1-h}c/y)$ and $\ln(c/y)$ respectively. The maximum stays at $y=b$ throughout $[a,b]$. The preceding argument also works when $c$ varies towards a fixed positive value, hence convergence is locally uniform there.

## Propagating equality from one radius

Put $`A=\{z:a<|z|<b\}`$ and

~~~math
 u_n(z)= S^{-1}\ln|F_h(gz)|,\qquad
                   V(z)=b(1+\ln(|z|/b))-h .
~~~

By positivity of coefficients and (4), $`u_n\le V+o(1)`$ uniformly on compact subsets of $A$ and equality holds up to $o(1)$ on the positive radius. Since $V$ is harmonic throughout $A$, this implies

~~~math
                       u_n\to V\quad\text{in } L^1_{\rm loc}(A).       \tag{5}
~~~

Indeed on any relatively compact connected subannulus take $`\epsilon_n\downarrow0`$ so $`D_n=V+\epsilon_n-u_n`$ is nonnegative there. It is superharmonic. Every disk centered at a fixed positive point and contained with its closure in the subannulus has average deficit $o(1)$. To continue along a path inside the subannulus, take a fixed small radius $r$ with room for disks of radius $4r$ along the path, and use steps shorter than $r/2$. From an integral $o(1)$ on the disk of radius $2r$ at one step, find a point with deficit $o(1)$ within $r/2$ of the next center by averaging. The disk of radius $3r$ about that point covers the next disk of radius $2r$, so its integral again tends to zero. A finite cover proves (5).

The circular mean at radius $e^t$ is, by Jensen,

~~~math
        J_n(t)=\frac1S\sum_j\ln^+(e^t g|\xi_{h,j}|) .
~~~

Zero roots contribute zero. By (5) these convex functions converge in local integral mean on $(\ln a,\ln b)$ to the affine function $b(1+t-\ln b)-h$. Consequently values converge locally uniformly and both one-sided derivatives converge to $b$ at every interior point. For example pass to a subsequence converging almost everywhere, and bound the slopes at any interior point by secants between two convergence points on each side. This also gives convergence of the values, and the argument applies to every subsequence. The two derivatives count the roots with the two possible endpoint conventions in (1). Subtract $t$ times the corresponding derivative from $`J_n(t)`$ for the second assertion.

## Restriction to any ray

We give a detail about logarithmic singularities because plane integral convergence alone would not justify restriction to a line. Take a small disk of radius $5r$ relatively compact in $A$. By (5) choose a center $`z_n`$ within $r/4$ of its center with $`D_n(z_n)=o(1)`$. Choose a radius $`R_n\in[3r,4r]`$ so there are no zeros on its circle about $`z_n`$. By (1) the number of zeros of $`F_h(gz)`$ in the disk is $o(S)$. Inside it the deficit equals its harmonic extension from the boundary plus the sum of the positive disk Green functions at those zeros divided by $S$. This follows by subtracting the logarithmic poles. The extension is nonnegative, with value $o(1)$ at $`z_n`$, so it is uniformly $o(1)$ on the original disk of radius $r$ by Harnack's inequality.

Each Green function with pole $\zeta$ on the larger disk is bounded above by $`\ln(2R_n/|z-\zeta|)`$ inside it, by the disk formula. On a line segment in the disk of radius $r$ the integral of this bound is $O(r)$ uniformly in the pole, by projecting the pole onto the line. Thus the total contribution is $o(1)$. Covering the desired segment proves (2).

In particular, for any fixed ray we can select $`c_n\to b`$ from below such that

~~~math
                S^{-1}\ln|F_h(gc_n e^{\mathrm i\theta})|\to b-h.      \tag{6}
~~~

Apply (2) on successively smaller closed intervals approaching $b$, taking the input sufficiently far along the sequence for each interval. This selects nearby points. It makes no assertion at a prescribed zero of the polynomial.
