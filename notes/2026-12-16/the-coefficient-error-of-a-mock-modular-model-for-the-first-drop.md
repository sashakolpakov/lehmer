# The coefficient error of a mock modular model for the first drop

Let $L(q)=5/4+\sum_{n\ge1}a_nq^n$ be the parity Lambert series of the first-drop selector. Its coefficients are $a_n=\sum_{m\mid n}m c_m$, with $c_m=(G_{64m^6}/1024)\bmod2$ the bits of the unrestricted integer scores. In either branch $0\le a_n\le n^2$. At the benchmark $L=(31E_2(31z)-E_2(z))/24$. After a first drop the set of $m$ with $c_m=1$ is finite and contains one. [Derivation of the two alternatives](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

Suppose a model has coefficients $b_n$ from the holomorphic part of a scalar harmonic weak Maass form $F$ of weight $k$ on $\Gamma_0(N)$. Assume a unitary multiplier, translation by one with trivial multiplier at infinity, and a cuspidal shadow $g=\xi_k F$. Allow finite holomorphic principal parts at all cusps. If $g\ne0$, **there is a fixed congruence class modulo $N$ on which every sufficiently large coefficient error is exponentially large in $\sqrt n$**. More precisely, on that class,
~~~math
 |b_n-a_n|\sim C n^{k/2-3/4}\exp(4\pi\sqrt{A n}),\qquad C>0.       \tag{1}
~~~
Here $A$ is determined by the cusp orders below. For integral weight and trivial character, $4\pi\sqrt A\ge4\pi/N$. The same conclusion holds for a weakly holomorphic form that has a cusp pole. These statements also apply to the ordinary-width selector at any fixed threshold, or to any target with polynomially growing coefficients.

## Which cusp supplies the progression

At each rational $r=a/c$ in lowest terms with $c>0$, choose a matrix in $\mathrm{SL}_2(\mathbb Z)$ sending infinity to $r$. In this unscaled coordinate the cusp width is $w_r$. Write $m_r$ for the largest polar order in the parameter $\exp(2\pi iz/w_r)$ after applying the weight slash, setting $m_r=0$ if there is no negative exponent. With a multiplier the order can be fractional. Put
~~~math
 A=\max_{r=a/c\in\mathbb Q}\frac{m_r}{w_r c^2},\qquad
 \mathcal R=\left\{r\bmod1:\frac{m_r}{w_rc^2}=A\right\}\quad(A>0).
~~~
A nonzero cuspidal shadow forces a pole somewhere. Indeed the Bruinier–Funke pairing expresses the squared Petersson norm of $g$ in terms of its positive coefficients paired with the negative principal-part coefficients of $F$ at the cusps. If every principal part has only a constant, the norm is zero. An equivalent proof applies Stokes' theorem to the invariant differential $F(z)g(z)\,dz$ on truncated domains: cusp decay of $g$ makes every boundary integral tend to zero if $F$ has no polar term. Thus $A>0$. [Scalar principal-part pairing, Proposition 2.5](https://pure.mpg.de/rest/items/item_3240247_2/component/file_3240248/content#page=9)

Both the order and width are fixed on a cusp class. On $\Gamma_0(N)$ every class has a representative with denominator $c\mid N$ and all denominators in that class are multiples of this $c$, since their gcd with $N$ equals $c$. Thus a maximizer has denominator dividing $N$, $\mathcal R$ is finite, and the nonmaximal positive values of $m_r/(w_r c^2)$ are bounded strictly below $A$. The class of infinity has a finite representative with denominator $N$. For trivial character in integral weight all nonzero polar orders are at least one, and $w_r=N/\gcd(c^2,N)$ gives $w_rc^2\le N^2$ at a maximizing denominator. [Cusp representatives and widths](https://openmaths.org/courses/LG-MF/LG-MF-02.html)

## Extracting the coefficient at the maximizing cusps

Write $F=F^++F^-$ in its Fourier expansion at infinity. Uniformly in $x$, $F^-(x+iy)=O_F(y^{-D})$ for some $D$ as $y\downarrow0$. In fact the shadow is cuspidal and has polynomially bounded coefficients, so the coefficients of $\Gamma(1-k,4\pi j y)q^{-j}$ in $F^-$ are also polynomially bounded in $j$. For $j y\le1$ the incomplete gamma factor is bounded by a fixed power of $(j y)^{-1}$. For $j y\ge1$ its product with $|q^{-j}|$ is exponentially decreasing in $j y$ up to a polynomial factor. Summing proves the claim. [Fourier expansion and shadow of a harmonic Maass form](https://academic.oup.com/imrn/article/2023/18/15729/6827514)

For $A>0$ take $y=\sqrt{A/n}$ in the coefficient integral
~~~math
 b_n=e^{2\pi n y}\int_0^1 F^+(x+iy)e^{-2\pi i n x}\,dx .
~~~
The preceding polynomial bound permits replacing $F^+$ by $F$ with an error $O_F(y^{-D}e^{2\pi n y})$. Use arcs $|x-r|\le y^{5/4}$ around $r\in\mathcal R$, measuring distance modulo one. Off these arcs the modular transformation and the finite cusp expansions give
~~~math
 |F(x+iy)|\ll_F y^{-D'}\exp(2\pi A/y-\kappa y^{-1/2})
~~~
for some $\kappa>0$. To see this, reduce to a compact subset of a fundamental domain or to one of finitely many cusp neighborhoods. The compact part costs only a power of $y^{-1}$. In a cusp neighborhood represented at $a/c$ the transformed height is $v=y/(c^2((x-a/c)^2+y^2))$, and growth there is at most $O_F((1+v)^{D'} e^{2\pi m_rv/w_r})$ before the weight factor. For $y$ small one has $c\ne0$ in such a neighborhood and $v\le1/y$, so the weight factor costs only a power of $y^{-1}$. The nonmaximizing fractions save a fixed multiple of $1/y$ in the exponent. A maximizing fraction off its arc saves a multiple of $y^{-1/2}$ by the displayed formula for $v$.

On the arc of a maximizer write $t=x-r$. The inverse cusp coordinate is $-d/c-1/(c^2(t+iy))$, where $d$ is the bottom right matrix entry. The leading polar term therefore contributes a nonzero cusp constant times
~~~math
 (t+iy)^{-k}\exp(2\pi i A/(t+iy)).
~~~
All lower cusp terms have an exponential saving since the cusp height is comparable to $1/y$ there. Set $t=u y^{3/2}$. At each fixed $u$, after removal of $\exp(2\pi A/y)$ the exponential in this expression times $e^{-2\pi i n t}$ tends to $e^{-2\pi A u^2}$: the linear terms cancel by $n=A/y^2$. On the whole arc its absolute value after normalization is bounded by $e^{-\pi A u^2}$ for small $y$, by the exact real part $2\pi A y/(t^2+y^2)$. The power factor divided by $y^{-k}$ is bounded and tends to a nonzero constant. Dominated convergence and the minor-arc estimate now give nonzero constants $B_r$ such that
~~~math
 b_n-a_n=n^{k/2-3/4}e^{4\pi\sqrt{An}}
      \left(\sum_{r\in\mathcal R} B_r e^{-2\pi i n r}+o(1)\right).
~~~
Subtracting the polynomially bounded $a_n$ does not change the asymptotic. The finite sum is periodic modulo $N$. Orthogonality of its distinct characters yields mean square $\sum_r |B_r|^2>0$. Its maximum square is at most $|\mathcal R|\sum_r|B_r|^2$ by Cauchy–Schwarz. Hence it is nonzero on a fraction at least $1/|\mathcal R|$ of the classes, proving (1).

## What this excludes for the actual coefficients

If $\log(1+|b_n-a_n|)=o(\sqrt n)$ outside a set of density zero, a model in the stated cuspidal-shadow class can only be a holomorphic modular form at every cusp. Indeed (1) rules out any pole, the pairing then kills the shadow, and $\ker\xi_k$ consists of weakly holomorphic forms. This remains a restriction even if arbitrary errors are allowed on the density-zero set.

After a first drop $L$ is nonconstant and rational in $q$, with only finitely many poles in a period. It cannot itself be a holomorphic modular form of positive weight at any level. At all but finitely many rationals $1/(jN)$ it is bounded from the upper half-plane, whereas an exact holomorphic modular realization with constant term $5/4$ would have order $y^{-k}$ along each of those vertical lines by the transformation fixing the cusp class of infinity. In weight zero holomorphy on the compact modular curve forces constancy, and in negative weight there are no nonzero holomorphic forms with unitary multiplier.

In weight two and trivial character one can also allow a shadow holomorphic but noncuspidal at the cusps. It then has weight zero and is constant. A scalar multiple of the completion $E_2^*=E_2-3/(\pi y)$ accounts for it; the remaining model is weakly holomorphic. For exact equality with $L$, its coefficients have polynomial growth, so the weakly holomorphic part has no cusp pole by (1). This would make $L$ a sum of a holomorphic modular form and a scalar multiple of $E_2$. The same regular cusps $1/(jN)$ exclude this in the finite branch: the constant term $5/4$ still gives a nonzero leading $y^{-2}$ term, while the $E_2$ transformation anomaly is only $O_j(y^{-1})$. [Weight-two transformation and the finite-branch cusp expansion](../2026-12-15/the-fricke-fixed-point-and-quasimodularity-of-the-first-drop-lambert-series.md)

For a prefix agreeing with the benchmark, this argument gives no upper bound on the index of a later first omission. The obstruction concerns infinitely many coefficients of a fixed proposed completion. Determining which branch the unrestricted scores occupy still requires an arithmetic estimate on those scores.
