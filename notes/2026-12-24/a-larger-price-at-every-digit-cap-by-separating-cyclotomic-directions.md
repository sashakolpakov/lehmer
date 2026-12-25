# A larger price at every digit cap by separating cyclotomic directions

## An approximation by the lattice minimum

Let $p$ be prime, $x\in\mathbb F_p^\times$, and $N\ge1$. Set

~~~math
 A=\sum_{i=0}^{N-1}\{0,x^i\},\qquad
 S(h)=\ln|hA|,\qquad S=S(1),\qquad s=S/N,\qquad L=\ln(1/s).
~~~

For the lattice $\Lambda$ of integer relations on this list of powers use the minimum

~~~math
 B_N(v)=\min_{U\subseteq\Lambda}
                    \big(\ln\det U+v(N-\mathrm{rank}\,U)\big)
~~~

over sublattices, with Euclidean covolume in the span.

**Theorem.** For sufficiently small $s$, simultaneously for all integers $h\ge1$,

~~~math
     \boxed{\displaystyle
        B_N\left(\ln h+\frac{L+\ln L}{2}\right)
                         = S(h)+O(S/L).}                            \tag{1}
~~~

The constant is absolute. There is no order condition on $x$ or comparison of $N$ with the bit length of $p$. Compared with the [half-logarithm bound](../2026-12-23/a-power-saving-at-saturation-for-every-prime-and-every-alphabet.md#counts-at-one-multiplier), this increases the price by $\tfrac12\ln L+O(1)$ at the cost of a larger additive error. Simply charging the increase to all $O(S/L)$ remaining dimensions would cost $O(S\ln L/L)$.

## The projected prefix

If $A$ fills the prime field, take $U=\Lambda$. Otherwise the [recurrence construction](../2026-12-23/a-power-saving-at-saturation-for-every-prime-and-every-alphabet.md#obtaining-a-recurrence-even-if-the-full-lattice-minimizes) gives a monic integer polynomial $F$ of positive degree with unit constant term and $F(x)=0\bmod p$. The log count $S_F$ of binary remainders modulo $F$ at width $N$ satisfies $S\le S_F\ll S$.

Let $M$ be the greatest-rank minimizer at price $a=\ln\sqrt2$ inside the lattice of fitting integer multiples of $F$ at width $N$. This lattice is contained in $\Lambda$. Let $E$ have orthonormal rows spanning the orthogonal complement of $M$, put $`k=N-\mathrm{rank}\,M`$ and $J=E\Lambda$. Then $J$ is a lattice of rank $k$ by rationality of the projection space before choosing coordinates. Also $M$ is saturated in $\mathbb Z^N$ by minimality and saturation of the lattice of multiples, so $\ker E\cap\Lambda=M$.

Use the [quotient volume estimate in the proof of (3)](../2026-12-23/a-power-saving-at-saturation-for-every-prime-and-every-alphabet.md#passing-the-half-logarithm-to-a-quotient) and the [shortened projection estimate (3)](../2026-12-23/the-half-logarithm-with-constant-loss-for-every-dimension.md#normalizing-the-shortened-projection). With $E_0$ a prefix of $n_0$ columns of $E$ and $K_0=E_0[-1/64,1/64]^{n_0}$, they give

~~~math
 \begin{aligned}
 S(h)&\ge\ln\det M+\ln\mathrm{vol}(hK_0\bmod 2J)
                       -k\ln2-O(Ss^{1/20}),
 \\ \ln\det(E_0E_0^{\mathsf T})&\ge -O(Ss^{1/20}).
 \end{aligned}                                                       \tag{2}
~~~

Indeed the rate used there is $S_F/N\asymp s$ and the parameter $Y$ is $O(S_F)$. The quotient volume uses ordinary Lebesgue measure on a fundamental domain. We keep the full projection $E$ for estimating columns and use the determinant in (2) when taking the volume of a smaller set inside $hK_0$.

## A short recurrence for every row

At each width $w\le N$ take the analogous greatest-rank minimizer for multiples of $F$ at price $a$. Its cost is at most $48S_F$ by the [binary comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). The [shift inclusions and equal-codimension argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) apply since isometric padding by zeros and shifting preserve divisibility. On $[N/6,N/4]$ the codimensions are positive, nonincreasing and $O(S)=o(N)$ as $s\to0$. Hence some consecutive pair has the same codimension $D$.

At its first width $w$ the optimizer consists of the fitting integer multiples of a primitive polynomial $Q$ of degree $D$ with both endpoints nonzero. Here saturation follows as for $M$. Its $w-D$ shifts have log volume at most $48S_F$, so Jensen's inequality on the monic-multiplier residuals gives $H_Q=\ln M(Q)\ll s$. Both endpoints are therefore units and we take $Q$ monic. All fitting shifts of $Q$ at width $N$ lie in $M$ by the shift inclusions. In particular $k\le D$ and every row of $E$ is orthogonal to all these shifts.

For a monic polynomial $U$ write $t_w(U)$ for the log volume of its first $w-\deg U$ shifts. Write $C$ for the cyclotomic part of $Q$, with multiplicities, and $f=D-\deg C$. By the [total nontorsion degree theorem (1) and multiplicity bound (2)](the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part),

~~~math
               k\le D\ll S/L,\qquad f\ll S s^{1/3}/L .              \tag{3}
~~~

Indeed $D\le w/2$ and we use a fixed large multiple of $S$ as the budget for $t_w(Q)$, giving rate comparable to $s$.

## An endpoint estimate for the cyclotomic part

For monic $U$ of degree $d_U$ and $n\ge d_U$ put

~~~math
 a_n(U)=\ln\min_{R\ {\rm monic},\ \deg R=n-d_U}\|U R\|_2 ,
              \qquad E_U(j)=t_{j+d_U}(U)-jH_U .
~~~

Use complex coefficients in the minimum. For real $U$ the unique minimizer is real. The quantity $a_n(U)$ is the log length of the last orthogonal residual at width $n+1$. Its excess over $H_U$ is nonnegative by Jensen and nonincreasing in $n$ by shifting trials. Thus $E_U(j)$ is nondecreasing and concave from zero.

We first show

~~~math
                   0\le a_{w-1}(Q)-H_Q\ll s/L.                      \tag{4}
~~~

Put $j=w-D$ and $i=\lfloor j/2\rfloor$. By the [angular estimates (4) and (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
      E_Q(j)-E_Q(i)
         \ll D+\frac{E_Q(i)+D}{\ln(i/D)}\ll S/L .
~~~

In detail, (8) there bounds the difference of the two variational maxima by a constant times the energy at $i$ divided by $\ln(i/D)$, as $j/i$ is bounded. By (4) there the energy is at most $2E_Q(i)+D$ and passage back to the determinants costs at most $D/2$. We have $i\asymp N$, $\ln(i/D)\gg L$ and $E_Q(i)\le t_w(Q)\ll S$. Concavity gives (4) by dividing the difference by $j-i$.

Replace each exterior root $z$ of $Q/C$ by $1/\bar z$ and keep the polynomial monic, obtaining $U$. On the unit circle $|Q|=e^{H_Q}|CU|$. Parseval and the restriction to multipliers divisible by $U$ now give

~~~math
                a_{w-1}(C)\le a_{w-1}(Q)-H_Q\ll s/L .               \tag{5}
~~~

No estimate for the full shift volume of $C$ is needed.

Let $V_U$ denote the orthogonal complement in $\mathbb R^N$ of the fitting shifts of a real monic polynomial $U$. For $U=Q,C$ the squared projection of any coordinate unit vector onto $V_U$ is at most $1-\exp(-2a_{w-1}(U))$. Indeed each position is an endpoint of a length-$`w`$ interval inside $[0,N)$, since $2w\le N$. At the last position of that interval the normalized last orthogonal residual has coordinate $\exp(-a_{w-1}(U))$. At the first position reverse the polynomial and the interval. The reversed polynomial, made monic by a sign, has identical shift volumes at every width by reversing the rows and columns, so the same bound holds.

The row space of $E$ lies in $V_Q$ and $V_C\subseteq V_Q$ has codimension $f$ there. Let $Z$ be the subspace of $\mathbb R^k$ carried by $E^{\mathsf T}$ into $V_C$. Its codimension is at most $f$. For the columns $e_i$ of $E$, (4), (5) and $H_Q\ll s$ give

~~~math
              \|e_i\|^2\ll s,\qquad
                    \|\mathrm{proj}_Z e_i\|^2\ll s/L.
~~~

Take $T$ equal to the identity on $Z$ and $L^{-1/2}$ times the identity on its orthogonal complement. Then

~~~math
                 \|T e_i\|^2\ll s/L,\qquad
                      \ln\det T\ge-\tfrac f2\ln L .                 \tag{6}
~~~

## Volume and Gaussian summation

Put $\beta=h\sqrt{L/s}$ and $v=\ln\beta$. For a small enough absolute $c>0$, by (6) the following set lies in $hK_0$,

~~~math
            U_0=E_0\prod_{i=1}^{n_0}
                       [-c\beta\|Te_i\|,c\beta\|Te_i\|].
~~~

Also $U_0$ lies in the ball of radius $c\beta\sqrt k$ by contraction and $`\sum_i\|Te_i\|^2\le k`$. By the zonotope volume formula, Hadamard's inequality applied to $TE_I$ and Cauchy–Binet,

~~~math
 \begin{aligned}
   \mathrm{vol}(U_0)
      &=(2c\beta)^k\sum_{|I|=k}|\det E_I|\prod_{i\in I}\|Te_i\|
      \\ &\ge(2c\beta)^k\det T\det(E_0E_0^{\mathsf T}),
 \end{aligned}
~~~

where $E_I$ consists of the columns indexed by $`I\subseteq\{1,\ldots,n_0\}`$. It follows that

~~~math
      \ln\int_{U_0}\exp(-\pi\|y\|^2/\beta^2)\,dy
                   \ge kv-O(k+f\ln L+Ss^{1/20}).                    \tag{7}
~~~

For a lattice $D$ write $`\rho_b(D)=\sum_{z\in D}\exp(-\pi\|z\|^2/b^2)`$. Choose a greatest-rank minimizer $\Gamma\subseteq J$ of $`\ln\det\Gamma+v(k-\mathrm{rank}\,\Gamma)`$, write $`j=\mathrm{rank}\,\Gamma`$ and let $J'$ be the projection of $J$ off its span. By [minimality and primitivity](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), $\beta\Gamma^\vee$ and $\beta^{-1}J'$ are weakly stable, meaning all sublattice determinants are at least one. For the first assertion, a primitive dual sublattice is dual to the orthogonal quotient by its kernel, and each rank-$`i`$ quotient has determinant at most $e^{vi}$ by testing that kernel. The second follows by adjoining lifts of sublattices of $J'$.

Poisson summation makes the centered Gaussian sum maximal among translates. Sum on the fibers over $2J'$ first, then apply Poisson summation inside $`\mathrm{span}\,\Gamma`$ to get

~~~math
 \rho_\beta(2J)\le\rho_\beta(2J')\rho_\beta(2\Gamma)
       =\rho_{1/2}(\beta^{-1}J')\,
             \frac{\beta^j}{2^j\det\Gamma}\,
                            \rho_2(\beta\Gamma^\vee)
       \le \frac{\beta^j}{\det\Gamma}\exp(O(k)).
~~~

The last inequality uses the [weakly stable Gaussian estimate, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19), at two fixed scales. Zero-dimensional factors are one.

Periodize the integrand in (7) over $2J$. Its integral on $U_0$ is at most $\mathrm{vol}(hK_0\bmod 2J)\rho_\beta(2J)$. Consequently (2) gives

~~~math
        S(h)\ge \ln\det M+\ln\det\Gamma+(k-j)v
                            -O(k+f\ln L+Ss^{1/20}).
~~~

The inverse image of $\Gamma$ in $\Lambda$ under $E$ has kernel $M$, determinant $\det M\det\Gamma$ and codimension $k-j$. It is a trial for $B_N(v)$. The error is $O(S/L)$ by (3), proving the upper bound for the minimum.

## The opposite inequality from a projected cube

Take $v=\ln h+(L+\ln L)/2$ and a minimizing lattice $U$ for $B_N(v)$ with codimension $r$. At $r=0$ use $S(h)\le\ln p$. Otherwise $\det U<p$ since the full prime kernel costs $\ln p$. By minimality $U$ is primitive in the prime kernel. It is also saturated in $\mathbb Z^N$, since the alternative would give index $p$ in its saturation and determinant at least $p$.

Project orthogonally off its span. The projected integer lattice has determinant $1/\det U$ by completing a basis. The projected unit cube centered at zero contains a fundamental cell by rounding in the original coordinates and selecting one point per coset measurably. Each projected reading has a unique prime value by saturation. Attaching a cell to each projected reading at digit cap $h$ gives the bound

~~~math
             S(h)\le\ln\det U+r\ln(h+1)+\tfrac12\ln\binom Nr .
~~~

Indeed the enclosing projected cube has side length $h+1$ before projection, and the sum of absolute maximal minors for the orthonormal projection rows is at most $\sqrt{\binom Nr}$ by Cauchy–Binet. Thus

~~~math
           S(h)-B_N(v)\le \frac r2\ln\frac{4\mathrm e S}{rL}
                      \le \frac{2S}L,
~~~

using $e^{-L}=S/N$ and maximizing over positive real $r$. This proves (1), with the upper and lower bounds using exactly the same price.
