# The critical cusp error for modular approximation of the first drop

Let $G_k$ minimize $2^{\deg P}\|P^{[k]}\|_1$ over the minimal polynomials of nontorsion algebraic units. The roots of $P^{[k]}$ are the $k$th powers of those of $P$, counted with multiplicity. For the parity of $G_{64m^6}/1024$ let $S$ be the set of indices at which it is odd. Put $q=e^{2\pi iz}$ and
~~~math
 L_S(z)=C+\sum_{m\in S}\frac{m q^m}{1-q^m},
 \qquad C=5/4,\qquad E(z)=\frac{31E_2(31z)-E_2(z)}{24}.
~~~
A first drop means that the degree-ten benchmark strictly loses at some dyadic width at least 64. If it wins throughout these widths, $S=\{m:31\nmid m\}$ and $L_S=E$. If the benchmark loses, $S$ is a finite nonempty subset of the same set. Writing $M$ for its first missing eligible index, every $m\in S$ is less than $(17/6)^{1/6}M$, and all eligible indices less than $M$ belong. The factor 31 comes from the multiplicative orders of the roots of the benchmark polynomial modulo two. [Parity and first omission](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md)

For $\beta>0$ define two distances to holomorphic modular forms $F$ of weight two on congruence subgroups of arbitrary finite level:
~~~math
 d_\beta=\inf_F\sup_{y>0} y^\beta|L_S(iy)-F(iy)|,\qquad
 D_\beta=\inf_F\sup_{x\in\mathbb R,\ y>0} y^\beta|L_S(x+iy)-F(x+iy)|.
~~~
The same $F$ must work at all heights in each supremum. If $L_S=E$, both distances are zero. After any first drop the exact answers, with $A=|S|$, are
~~~math
 d_\beta=\begin{cases}
 \infty&0<\beta<1,\\ A/(2\pi)&\beta=1,\\ 0&\beta>1,
 \end{cases}
 \qquad
 D_\beta=\begin{cases}
 \infty&0<\beta<2,\\ 0&\beta\ge2 .
 \end{cases}                                                     \tag{1}
~~~
In particular even arbitrarily accurate, global $O(y^{-2})$ approximation by genuine modular forms of increasing level is available in both cases. For some $0<\epsilon<2$, finiteness of $\sup_{x\in\mathbb R,\ y>0} y^{2-\epsilon}|L_S(x+iy)-F(x+iy)|$ for **one** such form would prove the sharp benchmark. On the imaginary axis the borderline distance is a positive count after any drop. Measuring it to accuracy below $1/(4\pi)$ recovers $A$ by rounding. This measure of proximity differs from the fixed-level error relative to $E(iy)$, whose two possible values are zero and one half. [Fixed-level theorem](the-best-relative-modular-approximation-at-two-fricke-related-heights.md)

## The lower bounds and the exact critical error on one ray

Suppose $S$ is finite. At $y\downarrow0$, $y L_S(iy)\to A/(2\pi)$. A weight-two form at the cusp zero has either a nonzero $y^{-2}$ leading term or is $O_F(y^{-2}e^{-c_F/y})$. This proves the ray lower bounds through $\beta=1$. For the entire upper half-plane any approximant with finite norm must have constant $C$ at infinity, since $y^\beta\to\infty$ there. Choose $K\ge1$ such that its group contains the principal subgroup $\Gamma(K)$. The transformation by the matrix with rows $(1,0),(K,1)$ gives
~~~math
       \lim_{y\downarrow0} y^2 |F(1/K+iy)|=|C|/K^2.
~~~
The finite Lambert sum has magnitude at most $|C|+A/(2\pi y)$ throughout the upper half-plane. This proves the infinite distances for $D_\beta$ and gives the lower bound $|C|/K^2$ on the full $\beta=2$ error for that group. [Fourier expansions of modular forms at cusps, §§1–2](https://www.jmilne.org/math/CourseNotes/MF.pdf)

For the ray upper bound at $\beta=1$, one can approximate the constant $C$ by the modular forms $H(kz)$ with $k$ a positive integer, for any holomorphic weight-two form $H$ with constant $C$ at infinity and zero constant at the cusp zero. A concrete choice is a scalar multiple of $E(z)-31^2 E(31z)$: the coefficients of $y^{-2}$ at zero cancel, and the constant at infinity is $C(1-31^2)$. Thus $\sup_y y|C-H(kiy)|=O(1/k)$ by the cusp expansions. Since $0\le y(L_S(iy)-C)\le A/(2\pi)$ at every height, this gives the matching upper bound in (1).

## Approximating at every height

The following construction works for any nonempty finite $S$ of indices prime to 31. Set $N=31^j$ with $N>6(1+\max S)$ and $j$ sufficiently large. Periodically extend $S$ by giving the classes $\pm m$ modulo $N$ weight one for each $m\in S$. Use two further pairs of residues $\pm a,\pm b$ with $a=(N-1)/3$, $b=(N-1)/2$, assigning weights $u,v$ respectively. All other classes have weight zero. Write $f$ for this even function on the units, extended by zero on nonunits. Its Lambert series is a weight-two Eisenstein series on $\Gamma_1(N)$ after adjoining the constant
~~~math
 C_f=-\tfrac N4\sum_{r=1}^N f(r)B_2(r/N),\qquad B_2(t)=t^2-t+1/6 .
~~~
This follows by expanding $f$ in even Dirichlet characters. The principal character gives $E$ and every other character gives the Eisenstein series with its generalized Bernoulli constant. [Character decomposition for the $31$-power tower](../2026-12-15/the-diamond-operator-at-32-on-eisenstein-series-for-the-first-drop.md#the-scores-and-the-modular-forms) · [Classical Eisenstein coefficient and constant formulas, Stein](https://wstein.org/books/modform/modform/eisenstein.html)

Choose $u+v=-A$ and $C_f=C$. This system is invertible with $|u|+|v|=O(A)$ because $B_2(1/3)-B_2(1/2)=1/36$. The resulting form $F_N$ matches the constant and all coefficients of the target through degree $a-1$. The discrepancy $b_m=f(m)-\mathbf1_{m\in S}$ vanishes below $a$, has absolute mass $O(A)$ in each interval of length $N$, and has partial sums $O(A)$: the periodic weights have sum zero over each full period.

On the imaginary axis the kernel $h_y(m)=m/(e^{2\pi my}-1)$ is decreasing. Abel summation gives $|F_N(iy)-L_S(iy)|\ll A h_y(a)$. Therefore for every $\beta>1$ the weighted error is $O_\beta(A N^{1-\beta})$ uniformly in $y$. At arbitrary $x$ the absolute value of each Lambert term is at most $h_y(m)$. Splitting the tail into successive length-$N$ intervals bounds the error by $O(A)\sum_{k\ge0}h_y(a+kN)$. Write $v=Ny$. As $a/N$ stays in $[1/4,1/3]$, this sum is $O(Nv^{-2})$ for $0<v\le1$ by monotone integral comparison, and $O(Ne^{-c v})$ for $v\ge1$. Thus for $\beta\ge2$ the full error is also $O_\beta(A N^{1-\beta})$. This proves the remaining cases of (1).

## Positive thresholds and ordinary binary sums

The proof of (1) uses only the finite-support alternative and the Eisenstein benchmark. For any fixed $1<t\le2$, take $S_t=\{m:31\nmid m,\ G_m\ge t^m\}$. If every measure is at least $t$, this gives $E$. If any measure is below $t$, one polynomial of measure $\mu<t$ and degree $d$ gives $G_m\le4^d\mu^m<t^m$ eventually. In both branches $1\in S_t$. Consequently a bound $d_1<1/(2\pi)$ for **one** such $t$ would prove a positive uniform gap. No such upper bound for the unrestricted scores is established here. [Ordinary-width threshold and score bounds](a-fixed-nonreal-mellin-value-for-the-first-drop-at-level-31.md#the-two-arithmetic-applications)

For an ordinary binary word in $\mathbb F_p$, let $w$ be the first width at which the subset sums of $1,x,\ldots,x^{w-1}$ reach $p^\delta$ distinct values, with $0<\delta<1$. Take $S=\{m:1\le m<w,\ 31\nmid m\}$. This is finite, and the critical distance gives the exact formula
~~~math
              2\pi d_1=w-1-\left\lfloor (w-1)/31\right\rfloor .
~~~
The formula follows also for the empty selector by the constant approximation above. A bound $d_1=O(\log p)$ uniform over the required multipliers would give exponential growth at binary width by cutting the long word into blocks. A bound on $d_{1+\epsilon}$ for fixed $\epsilon>0$ gives no restriction on $w$, since that distance is identically zero.
