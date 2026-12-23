# The energy of a zonoid with small fourth moment

For a bounded measurable set $K$ of positive volume in $\mathbb R^m$ put

~~~math
               e(K)=\frac{\int(1_K*1_K)^2}{|K|^3}.
~~~

This quantity is invariant under invertible affine changes of coordinates. We give a sufficient condition to attain the exponential rate of the sharp convolution inequality. It concerns only pairs of generating directions. The application is to the [limiting probability for ordinary subset sums](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#the-limiting-probability-at-one-unit).

## The statement

Let $\mu$ be a probability law on the Euclidean unit sphere with $\mathbb E uu^{\mathsf T}=I/m$. Define the symmetric zonoid $Z$ by its support function

~~~math
        h_Z(y)=m\int|\langle y,u\rangle|\,d\mu(u).
~~~

Equivalently $Z$ consists of the vectors $`m\int t(u)u\,d\mu(u)`$ with measurable $`|t|\le1`$, using closure if necessary. For two independent samples $u,v$ assume, as $m\to\infty$,

~~~math
                 m\,\mathbb E\langle u,v\rangle^4=o(1).              \tag{1}
~~~

Write $B$ for the closed unit ball and $R=\sqrt{2m/\pi}$. Then

~~~math
      \boxed{\begin{aligned}
          |Z|^{1/m}&=2\sqrt{\mathrm e}+o(1),
          \\ |Z\cap RB|&\ge e^{-o(m)}|Z|,
          \\ -\ln e(Z)&=m\ln(3\sqrt3/4)+o(m).
      \end{aligned}}                                                 \tag{2}
~~~

The last assertion also holds for any measurable $K\subseteq Z$ containing a translate of $(1-o(1))Z$. The proof needs no bound on the smallest width of $Z$.

## Sampling a determinant

Let $D$ be the absolute determinant of $m$ independent columns with law $\mu$. The zonotope formula gives $`|Z|=(2m)^m\mathbb E D/m!`$. For finite laws expand the sum of the absolute maximal minors, with a factor $m!$ for ordering. General laws follow by weak approximation, since support functions converge uniformly by their common Lipschitz bound at each fixed dimension. Expanding the square gives $\mathbb E D^2=m!/m^m$.

Sample instead with density $D^2/\mathbb E D^2$. As in the [determinant sampling calculation](the-volume-lost-at-the-neutral-boundary-of-binary-sums.md#a-lower-bound-for-the-full-projected-volume), if $P$ projects orthogonally off the first $m-r$ columns, the next column $y$ has density

~~~math
             Z_r(y)=m\|Py\|^2/r
~~~

relative to $\mu$. This follows by integrating over the remaining columns using isotropy. The next projector is $P-ww^{\mathsf T}$ with $`w=Py/\|Py\|`$ almost surely. Write $`\mathbb E_*`$ for the tilted expectation. Conditionally on the preceding columns $`\mathbb E_*ww^{\mathsf T}=P/r`$. Consequently for each fixed unit vector $x$, $`Z_r(x)`$ is a martingale as $r$ decreases from $m$ to one, starting at one.

Fix $\epsilon>0$ and consider steps with $r\ge\epsilon m$, $r\ge2$. The conditional mean squared increment, integrated against $x\sim\mu$, is bounded by

~~~math
    C_\epsilon \iint
         \frac{|\langle x,Py\rangle|^4}{\|Py\|^2}\,d\mu(x)d\mu(y),
~~~

with zero integrand for $Py=0$. Indeed subtracting the conditional mean from $m\langle x,w\rangle^2/(r-1)$ can only decrease the second moment, and the sampling density cancels one denominator. For $`\|Py\|^2\le\delta`$ the integral is at most $\delta/m$ by isotropy in $x$. On the rest it is at most $\mathbb E\langle u,v\rangle^4/\delta$. To see this, put $Q=P\otimes P$ and $C=\mathbb E[(u\otimes u)(u\otimes u)^{\mathsf T}]$. The integral of the numerator is $`\mathop{\mathrm{tr}}(CQCQ)\le\mathop{\mathrm{tr}}(C^2)`$ by orthogonal projection in the Hilbert–Schmidt norm. The last trace equals the fourth moment in (1).

Adding the orthogonal increments and letting $\delta$ tend to zero after $m$ gives

~~~math
       \sup_{r\ge\epsilon m}\mathbb E_*
                       \int (Z_r(x)-1)^2\,d\mu(x)=o(1).
~~~

The relative entropy of the whole tilted sample is the sum of the expected conditional entropies $`\int Z_r\ln Z_r\,d\mu`$. These are bounded by the displayed variances on the first portion and by $\ln(m/r)$ afterwards. The latter sum is $O(\epsilon m\ln(\mathrm e/\epsilon))$ for fixed $\epsilon$ and large $m$. Hence the joint relative entropy is $o(m)$. Applying Jensen to $\sqrt{\mathbb E D^2}/D$ under the tilted law yields

~~~math
               \sqrt{\mathbb E D^2}\,e^{-o(m)}
                          \le\mathbb E D\le\sqrt{\mathbb E D^2}.
~~~

Stirling's formula proves the first assertion of (2), including $`|Z|=|RB|e^{o(m)}`$.

## Getting volume inside the ball

For a standard Gaussian $g$ set

~~~math
                 X=m\int\mathop{\mathrm{sign}}\langle g,u\rangle\,
                                           u\,d\mu(u)\in Z .
~~~

We have $\mathbb E\langle g,X\rangle=m\sqrt{2/\pi}$. Writing $s=\langle u,v\rangle$, the angular measure in the plane of the two vectors gives expected product of the two signs equal to $(2/\pi)\arcsin s$. Hence

~~~math
    \mathbb E\|X\|^2=\frac{2m^2}{\pi}\mathbb E(s\arcsin s)
                     =\frac{2m}{\pi}+o(m)
~~~

by $s\arcsin s=s^2+O(s^4)$ on the closed interval and (1). It follows that $`\mathbb E\|X-\sqrt{2/\pi}\,g\|^2=o(m)`$. The length of $g$ divided by $\sqrt m$ tends to one in mean square. Therefore for some $`\delta=\delta_m\downarrow0`$ a set of directions of spherical probability at least $1/2$ satisfies

~~~math
                         R\,g/\|g\|\in Z+\delta RB .
~~~

By convexity this enlarged body meets $RB$ in volume at least $`|RB|/2`$.

To remove the enlargement put $\lambda=\sqrt\delta>0$ and pack a maximal disjoint family of translates of $\lambda Z$ with centers in $\delta RB$. Bound its cardinality by

~~~math
                   \frac{|Z+\sqrt\delta RB|}{|Z|}=e^{o(m)} .
~~~

Indeed the spherical mean support of $Z$ equals $`m\mathbb E|g_1|/\mathbb E\|g\|=R(1+o(1))`$, by independence of radius and direction. Volume radius is at most mean support by Brunn–Minkowski applied to rotated copies and averaging, so the bound follows from the first part of (2). The packing covers $\delta RB$ by translates of $2\lambda Z$, by maximality and symmetry. Thus translates of $(1+2\lambda)Z$ cover the enlarged body. One such translate meets $RB$ in volume at least $`e^{-o(m)}|RB|`$. The centered translate does at least as well by symmetry and Brunn–Minkowski applied to the opposite intersections. Shrink by $1+2\lambda$ to prove the second assertion in (2).

## Testing the Fourier transform with a Gaussian

More generally let $K$ have volume $`|RB|e^{o(m)}`$ and meet some translate of $RB$ in volume at least $`e^{-o(m)}|RB|`$. Both apply under the containment hypotheses following (2). Translate so that the ball is centered. Use $\widehat f(\xi)=\int f(x)e^{-2\pi i\langle x,\xi\rangle}dx$ with $`f=1_K`$. Plancherel and Hölder with $`g_t(x)=e^{-\pi t\|x\|^2}`$ give

~~~math
 \begin{aligned}
      e(K)&=\|\widehat f\|_4^4/|K|^3
          \\ &\ge \frac{(\int_K g_t)^4}{|K|^3\|\widehat g_t\|_{4/3}^4}
          \\ &\ge e^{-o(m)} |RB|\,e^{-4\pi t R^2}(4/3)^{3m/2}t^{m/2}.
 \end{aligned}
~~~

Take $t=m/(8\pi R^2)$. Since $`|RB|^{1/m}\sim R\sqrt{2\pi\mathrm e/m}`$, the lower bound is $(4/(3\sqrt3))^m e^{-o(m)}$. The matching upper bound is [Beckner's sharp convolution inequality](https://doi.org/10.1073/pnas.72.2.638), as in [the energy bound (5)](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#the-limiting-probability-at-one-unit). This proves (2).
