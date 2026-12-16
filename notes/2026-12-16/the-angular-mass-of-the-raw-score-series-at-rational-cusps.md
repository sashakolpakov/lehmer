# The angular mass of the raw score series at rational cusps

Let $G_m$ be the minimum of $2^{\deg P}\|P^{[m]}\|_1$ over minimal polynomials of nontorsion algebraic units. The roots of $P^{[m]}$ are the $m$th powers of the roots of $P$, counted with multiplicity. Put $A(m)=(\ln G_m)/m$, $a_j=A(2^j)$ and $h=\inf_P\ln M(P)$. For $q=e^{2\pi i z}$ write
~~~math
 F(q)=\sum_{31\nmid m}(\ln G_m)\frac{q^m}{1-q^m},\qquad
 E^+(q)=\sum_{31\nmid m}m\frac{q^m}{1-q^m}
       =\frac{31E_2(31z)-E_2(z)-30}{24}.
~~~
These scores include every competitor before testing whether a first drop occurs. The logarithmic weights themselves determine a limiting distribution on the circle.

**Theorem.** With $t=2^{-j}$, give $x\in\mathbb R/\mathbb Z$ the probability measure proportional to $|F(e^{-t+2\pi ix})|^2\,dx$. As $j\to\infty$ along a set of natural density one, these measures converge weakly to a probability measure supported on the reduced rationals. At each $a/c$ modulo one its mass is
~~~math
 \frac{D_c^2}{S},\qquad
 D_c=\frac{1-\gcd(c,31)^2/31}{c^2},\qquad
 S=\sum_{c\ge1}\varphi(c)D_c^2 .
 \tag{1}
~~~
In particular the cusp $x=0$ carries the fraction
~~~math
              \frac{\zeta(4)}{\zeta(3)}
                       \frac{1+31^{-2}}{1+31^{-1}}
~~~
of the total. At each of the thirty cusps $a/31$ the fraction is $31^{-2}$ times this value. The mass outside denominators $c\le C$ is $O(C^{-2})$ in the limiting measure.

On the same good scales the total mass satisfies
~~~math
   t^3\int_0^1|F(e^{-t+2\pi ix})|^2\,dx
        =(1+o(1))\,a_j^2\,\frac{\zeta(2)^2}{4}S.                      \tag{2}
~~~
At *all* real $t\downarrow0$ the left side tends to $h^2\zeta(2)^2 S/4$. In particular the normalized distribution in (1) is compatible with a vanishing absolute mass. The all-height weak limit of the unnormalized measures $t^3|F|^2\,dx$ has individual masses $h^2\zeta(2)^2D_c^2/4$.

## The arithmetic approximation near a rational direction

We use three score estimates. The sequence $a_j$ decreases to $h$, $A(M)\le A(m)$ whenever $M\ge2m$, and $a_j\gg(\ln j/j)^3$ for large $j$. Also $A(m)$ is bounded above by testing one fixed unit. The comparison follows by testing a degree-$d$ winner of log measure $H$, whose log score at width $m$ lies between $mH+d\ln2$ and $mH+2d\ln2$. The lower bound uses the degree-height inequality. [Score and degree estimates](the-dyadic-local-factor-of-the-unthresholded-score-series.md#why-the-dyadic-coefficients-detect-the-singularity) · [Previous comparison in the circle norm](../2026-12-15/the-eisenstein-profile-on-full-circles-for-the-graeffe-minimum.md)

Fix a dyadic integer $J$ and consider $J\le j<2J$. Put $U=\lceil10\log_2 J\rceil+3$ and $d_j=\ln(a_{j-U}/a_{j+U})$. Summing the nonnegative logarithmic decrements of $a_i$ shows $\sum_{J\le j<2J}d_j=O(U\ln J)$. For each growing $\omega(J)$ with $\omega(J)(\ln J)^2/J=o(1)$ we can therefore discard $O(J/\omega(J))$ indices and ensure
~~~math
    d_j\le\eta_J=\omega(J)(\ln J)^2/J .
~~~
The union of the retained dyadic blocks has natural density one. For $t^{-1}J^{-10}\le m\le t^{-1}J^{10}$ the scale comparison gives $A(m)=a_j(1+O(\eta_J))$ at these $j$. In the remaining ranges use $A(m)=O(1)$ and $a_j\gg J^{-3}$. At the small end the sum of the benchmark Lambert weights in absolute value is at most $J^{-10}t^{-2}$, by $m/(e^{tm}-1)\le1/t$. At the large end it is $O(t^{-2}\exp(-J^{10}/2))$. The sum of all weights is $O(t^{-2})$. Consequently
~~~math
   \sup_{|\xi|=1}t^2|F(\xi e^{-t})-a_j E^+(\xi e^{-t})|
                         \ll a_j(\eta_J+J^{-7}).                       \tag{3}
~~~

Write $w=t-i\theta$ with $|\theta|\le Kt$ for fixed $K$, and put $\xi=e^{2\pi ia/c}$. The transformation of $E_2$ at the reduced cusp $a/c$ gives, for $c^2t=o(1)$,
~~~math
  E^+(\xi e^{-w})=\frac{\zeta(2)D_c}{w^2}-\frac54
     + O_K\!\left(\frac1{c^2t^2}\exp[-b_K/(c^2t)]\right)              \tag{4}
~~~
with $b_K>0$. Indeed the transformed imaginary part is $2\pi t/(c^2|w|^2)$, and at $31a/c$ the reduced denominator is $c/\gcd(c,31)$. The terms proportional to $1/w$ cancel in $31E_2(31z)-E_2(z)$. [Transformation law and Fourier expansion of $E_2$](https://mmasdeu.github.io/modularforms/1_modformslevelone.html)

It follows that for any prescribed $C(J)=o(\sqrt J/\ln J)$, on a density-one set of $j$ the following estimate holds uniformly for all reduced fractions with $c\le C(J)$ and all $|\theta|\le Kt$:
~~~math
        F(\xi e^{-w})=(1+o(1))\,a_j\,\frac{\zeta(2)D_c}{w^2}.           \tag{5}
~~~
Choose $\omega$ slowly enough that $C(J)^2\eta_J=o(1)$ and apply (3). In particular the ratio of the values at $\xi=e^{2\pi i/31}$ and $\xi=1$ at the same radius tends to $-1/31$. The scale $a_j$ cancels.

## Computing the total mass

The coefficient of $q^n$ in $E^+$ is $e_n=\sigma_1(n/31^{v_{31}(n)})$. At $\Re s>3$ the Euler product gives
~~~math
 \sum_{n\ge1}\frac{e_n^2}{n^s}
 =\zeta(s-2)\frac{\zeta(s)\zeta(s-1)^2}{\zeta(2s-2)}
          \frac{(1-31^{1-s})^2(1-31^{2-s})}{1-31^{2-2s}} .
~~~
At a prime different from 31 this follows by summing $\sigma_1(p^k)^2p^{-ks}$ as a difference of geometric series. At 31 the coefficients of the local series are all one. The factor multiplying $\zeta(s-2)$ has an absolutely convergent Dirichlet series at $s=3$. If its coefficients are $b_m$, apply dominated convergence to $t^3\sum_m b_m\sum_k k^2 e^{-2tmk}$ using $t^3\sum_k k^2 e^{-2tmk}\ll m^{-3}$ and its limit $1/(4m^3)$. Thus Parseval gives
~~~math
  t^3\|E^+\|_2^2\longrightarrow
     \frac{\zeta(2)^2}{4}\frac{\zeta(3)}{\zeta(4)}
             \frac{(1-31^{-2})^2(1-31^{-1})}{1-31^{-4}}
     =\frac{\zeta(2)^2S}{4}.
~~~
Here the norm is on the circle of radius $e^{-t}$. For the last equality sum $\varphi(c)c^{-4}$ by its Euler product $\zeta(3)/\zeta(4)$, weighting the term at $31\mid c$ by an additional $31^2$ after factoring out $(1-1/31)^2$. This also gives the stated fraction at zero.

The error estimate for (2) uses the same three ranges of $m$ as (3). In the middle range the absolute value of each Fourier coefficient of $F-a_j E^+$ is bounded by $O(a_j\eta_J)$ times $e_n$. For $m\le H=t^{-1}J^{-10}$ the squared circle norm of the error is bounded by a constant times
~~~math
  \sum_{d,e\le H}\frac{de}{\exp(2t\,\mathrm{lcm}(d,e))-1}
       \le\frac{1}{2t}\sum_{d,e\le H}\gcd(d,e)
       \ll t^{-1} H^2\ln(2H).
~~~
The last estimate uses $\gcd(d,e)=\sum_{k\mid d,e}\varphi(k)$. Its square root is $o(a_j t^{-3/2})$. For $m>t^{-1}J^{10}$ every frequency $n$ exceeds this cutoff and its coefficient is $O(e_n)$. Parseval bounds the squared norm of that tail by $O(e^{-J^{10}}\|E^+\|_{2,t/2}^2)$, where the last norm is taken at radius $e^{-t/2}$. This proves (2). For unrestricted real $t\downarrow0$, $A(m)\to h$. The terms beyond any sufficiently large fixed cutoff have error coefficients bounded by $\epsilon e_n$ in $F-hE^+$. The finitely many earlier Lambert terms have norm $O_\epsilon(t^{-1/2})$. This proves $t^{3/2}\|F-hE^+\|_2\to0$.

## Why the limiting masses exhaust the circle

Integrate (5) over $|2\pi(x-a/c)|\le Kt$. After multiplying by $t^3/a_j^2$, the limit of this integral is
~~~math
        \frac{\zeta(2)^2D_c^2}{2\pi}\int_{-K}^K\frac{du}{(1+u^2)^2}.
~~~
The integral tends to $\pi/2$ as $K\to\infty$. The arcs around any fixed finite set of reduced rationals are disjoint for sufficiently small $t$. The limiting contributions over all reduced rationals sum to the total in (2), which proves the weak convergence in (1) by approximation with finitely many disjoint arcs. The same argument applies at all heights to $E^+$ by (4). The all-height norm comparison transfers its unnormalized weak limit to $F$ by Cauchy–Schwarz.

One shrinking arc already gives an absolute test. With $D_1=30/31$, at unrestricted real heights,
~~~math
 \lim_{t\downarrow0} t^3\int_{-t}^{t}|F(e^{-t+i\theta})|^2
                         \frac{d\theta}{2\pi}
   = h^2\zeta(2)^2D_1^2\left(\frac18+\frac{1}{4\pi}\right).            \tag{6}
~~~
The all-height circle-norm comparison permits restriction to this arc, and (4) evaluates the modular integral using $\int_{-1}^1(1+u^2)^{-2}\,du=1/2+\pi/4$. A positive lower bound on the left along any sequence tending to zero would prove a positive gap. To rule out a drop below the degree-ten benchmark of measure $\tau_0$, the precise lower bound needed is the right side with $h=\ln\tau_0$. The known benchmark gives the matching upper bound. The relative cusp distribution determines every fraction in (1) and leaves this absolute lower bound open. [Benchmark and first-drop equivalence](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)
