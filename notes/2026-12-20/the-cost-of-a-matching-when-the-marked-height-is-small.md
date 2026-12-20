# The cost of a matching when the marked height is small

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and let $x$ have order at least $n$ modulo $p$. Take $A$ to be the binary subset sums of $1,x,\ldots,x^{n-1}$. Suppose

~~~math
  m=\lfloor(1-\varepsilon)n/\ln n\rfloor,\qquad
  |Y+A|\ge2|Y|\quad (\varnothing\ne Y\subseteq mA).
~~~

Assume $n$ sufficiently large and $0\le\varepsilon\le\varepsilon_0$ for a sufficiently small absolute constant. Write

~~~math
      J=\ln n,\qquad L=\ln J,\qquad u=L/J,\qquad \xi=\varepsilon+u .
~~~

Use the [optimal relation and its unique marked factor](randomly-removing-factors-from-an-optimal-relation.md#consequence-for-a-matching). Write

~~~math
       F=P\prod_i Q_i^{m_i},\qquad H=\ln M(P),\qquad d=\deg P,
       \qquad B=\sum_i m_i^2\deg Q_i,
~~~

where $P$ is the irreducible factor vanishing at $x$, and the $Q_i$ are the other distinct monic irreducible factors. Write $r$ for the largest of the multiplicities, including the distinguished copy of $P$.

**Theorem.** With absolute constants,

~~~math
     \boxed{\displaystyle
       H\xi^2\min\{1,\xi+B/d\}\gg u^3,
       \qquad H\gg\max\left\{\frac{u^3}{\xi^2},
                                      \frac{u^3}{r^2\xi^3}\right\}.}    \tag{1}
~~~

When $H\le J^{-1/2}$, the same inequalities hold with $\xi$ replaced by the remaining budget $\Delta=\varepsilon-H_F/\ln2+C u$, where $H_F=\ln M(F)$ and $C$ is a sufficiently large absolute constant. In particular

~~~math
        \varepsilon+C u\ge \frac{H_F}{\ln2}
              +c_0\max\left\{\frac{u^{3/2}}{\sqrt H},
                                 \frac{u}{r^{2/3} H^{1/3}}\right\}
~~~

for an absolute $c_0>0$.

If $H\le u^{3/2+\eta}$ for a fixed $0<\eta<3/2$, then $\varepsilon\gg u^{3/4-\eta/2}$. This improves the [fourth-root saving](a-strict-saving-before-the-matching-threshold.md) in this range. At $\xi=O(u^{3/4})$ the marked height must be at least of order $u^{3/2}$. If also $H=O(u^{3/2})$, then $B\gg d$ and $r\gg u^{-3/8}$. When $r$ stays bounded, a matching at $\xi=O(u^{3/4})$ instead requires $H\asymp u^{3/4}$. The estimate leaves this last regime open.

## Determinant excess of the relation and of its marked factor

For any monic integer polynomial $C$ write $d_C=\deg C$, $H_C=\ln M(C)$ and $E_C(v)=\ln T_C(v)-vH_C$, where $T_C(v)$ is the volume of the first $v$ coefficient shifts. Use $D=\deg F$ and the width $w$ of the optimal relation. Set

~~~math
       Z=L+E_F(w-D)/d,\qquad U=1+E_P(w-d)/d.
~~~

The [matching estimates and the bound for distinct factors](randomly-removing-factors-from-an-optimal-relation.md#returning-to-the-prime-graph) give

~~~math
    d\asymp n/J,\qquad d\le D\le 2d,\qquad w=n-O(D),
    \qquad H\le H_F\ll\xi,\qquad Z\ll J\xi,
    \qquad \sum_i\deg Q_i\ll d\xi .                                 \tag{2}
~~~

More precisely the same proof gives $E_F(w-D)\le\varepsilon\ln p-(w-D)H_F+O(nu)$ and $\sum_i\deg Q_i\ll(E_F(w-D)+D)/\ln w$. Since $w-D=n-O(n/J)$ and $H_F\ll1$, choosing $C$ large enough gives $\Delta\ge u$, $Z\ll J\Delta$ and $\sum_i\deg Q_i\ll d\Delta$. Also $\Delta\ll\xi$.

We claim

~~~math
                 U\ll \min\{J,Z+JB/d\}.                              \tag{3}
~~~

The first bound follows from the [Vandermonde estimate](a-strict-saving-before-the-matching-threshold.md#the-dimension-that-can-survive-to-a-large-scale) for $P$. For the second use the [smoothed measures and variational estimate](randomly-removing-factors-from-an-optimal-relation.md#a-smoothed-norm-with-leading-constant-one) at common ambient width $w$. In particular $\nu_F$ is the optimizing density for $F$, with potential error $\bar h$ satisfying

~~~math
  (w-D)\bar h+\tfrac12\mathcal E(\nu_F)\le E_F(w-D)+D/2 .
~~~

Let $\sigma$ be the sum of the folded Poisson measures of the roots of $F/P$, each radius multiplied by $e^{-1/w}$, keeping all multiplicities. Then

~~~math
                     \mathcal E(\sigma)\le B\ln w+O(D).              \tag{4}
~~~

Indeed the coincident ordered pairs contribute at most $B\ln w+O(B/w)$ by the diagonal bound in the cited proof. For distinct roots the product of differences over all ordered pairs, counting multiplicity, is a nonzero rational algebraic integer by Galois invariance. Thus the same off-diagonal estimate gives at most $D^2/w+2D H_F$. Here $B\le D^2$.

Test the variational formula for $P$ by writing its folded measure as that of $F$ minus that of $F/P$. The replacement of the latter by $\sigma$ costs $O(D)$ by the [single-root smoothing bound (5)](randomly-removing-factors-from-an-optimal-relation.md#a-smoothed-norm-with-leading-constant-one). Completing the square gives

~~~math
     E_P(w-d)\le(w-d)\bar h+\tfrac12\mathcal E(\nu_F-\sigma)+O(D)
                          \ll dZ+JB ,
~~~

which proves (3).

## Pairing the full relation with powers of the marked factor

It remains to prove

~~~math
                        H Z^2 U\gg L^3                                \tag{5}
~~~

when $H\le J^{-1/2}$. For $H>J^{-1/2}$ the first bound of (1) already follows from $\xi\gg H$ and $H^4\ge J^{-2}\gg u^3$. In the small-height case we use the [powered tests (5) and the two energy comparisons (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#test-polynomials-of-full-irreducible-degree). The change here is to pair against the actual excess of $F$ at the matching width and remove every shared factor before forming the sum over primes.

Write $L_H=\ln(1/H)$. The [angular energy bound (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives

~~~math
        H^{-1/3} L_H \ll 1+E_P(\lceil dH^{-9}\rceil)/d\ll \ln d .
~~~

In particular $L_H\asymp L$, since $L_H\ge L/2$ and $\ln d\asymp J$. We use repeatedly the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). For a fixed polynomial $C$, $E_C(v)+d_C$ changes by at most an absolute factor between widths where the logarithms of width divided by degree are sufficiently large and comparable by absolute constants. This follows from (8) and monotonicity. It gives

~~~math
       U\gg H^{-1/3} L,\qquad
       1+E_P(\lceil dH^{-9}\rceil)/d\ll U .                           \tag{6}
~~~

If $Z\ge H^{-1/3} L$, (6) proves (5). Otherwise take

~~~math
            X=c L^2/(H Z),\qquad W=\lceil d H^{-5}\rceil ,
~~~

where $c>0$ is a sufficiently small absolute constant. Then $c L H^{-2/3}\le X\le c L/H$, $\ln X\asymp L$, and $XH\le c L$. By the [elementary prime count](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides) there are $s\asymp X/L$ primes in $[X,4X]$.

### Keeping a large coprime part of every test

For each such prime $q$ there is a squarefree monic integer polynomial $C_q$ and an integer $1\le h_q\le q$ satisfying

~~~math
      d_{C_q}=h_q d,\qquad H_{C_q}=h_q q H,\qquad
                     E_{C_q}(W)\ll h_q^2 d U .                        \tag{7}
~~~

The $C_q$ are pairwise coprime and every irreducible factor $R$ of $C_q$ satisfies $\ln|\mathrm{Res}(P,R)|\ge d_R\ln q$.

Here are the details for arbitrary power substitutions. Write $P(X_0)=P_0(X_0^a)$ with $a$ maximal. For $P_0$ use the [full-degree tests (5)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#test-polynomials-of-full-irreducible-degree), which apply since $4X\le8L_H^2/H^2$. Their construction gives a product of $h_q$ distinct irreducibles, each congruent to $P_0$ modulo $q$. Substitute $X_0^a$ to obtain $C_q$. It remains squarefree since its roots are nonzero, and all roots have absolute logarithmic Weil height $qH/d$. This distinguishes the primes and proves the measure assertion. Each factor $R$ divides one substituted irreducible, congruent to $P$ modulo $q$. Evaluating at a root of $R$ and taking norms proves the claimed resultant estimate, with nonvanishing by height.

For volumes, splitting into orthogonal classes of shifts gives $E_{P}(av)=aE_{P_0}(v)$ and the same identity for the substituted tests. At $v=\lceil(d/a)H^{-9}\rceil$ we have $av\le2\lceil dH^{-9}\rceil$. Monotonicity, subadditivity and (6) bound $1+E_{P_0}(v)/(d/a)$ by $O(U)$. Thus at $\lceil(d/a)H^{-5}\rceil$ shifts the cited test bound is $O(h_q^2(d/a)(U+qH))$, proving (7) since $qH\ll L$.

Put $G_q=\gcd(C_q,F)$ and $R_q=C_q/G_q$. Since $\sum_q\deg G_q\le D\le2d$, discarding at most four primes leaves $d_{R_q}\ge h_q d/2$. Keep $s\asymp X/L$ for the remaining count. For every retained prime,

~~~math
       \ln|\mathrm{Res}(F,R_q)|\ge\tfrac12 h_q d\ln q,
        \qquad E_{R_q}(W)\ll h_q^2 d U .                              \tag{8}
~~~

Indeed squarefreeness makes $R_q$ coprime to $F$, and the first assertion follows by multiplicativity. For the second, apply the [quotient estimate (7)](../2026-12-19/the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) at $W$ to $C_q,F$. Their degrees are $O(W)$, and $E_F(W)\ll d Z\ll d U$ by width comparison and (6). The extra degree and height term in that estimate is

~~~math
      (h_q d+D)(1+h_q q H+H_F)\ll h_q^2 d U.
~~~

### The mixed energy bound

Use the [folded resultant pairing (6)](../2026-12-19/a-simultaneous-degree-bound-for-all-nontorsion-prefix-factors.md#the-upper-bound-on-mixed-angular-energies) with the Fourier energy inner product. For any of the polynomials $C$ at $v$ shifts the density and mean error satisfy

~~~math
       v\eta_C+\tfrac12\|\nu_C\|^2\le E_C(v)+d_C/2.
~~~

For coprime polynomials $C,C'$ the pairing is at most

~~~math
      d_C(H_{C'}+\eta_{C'})+d_{C'}(H_C+\eta_C)
                                -\ln|\mathrm{Res}(C,C')|.
~~~

Take $w-D$ shifts for $F$ and $W$ for $R_q$. These exceed the degrees by a factor tending to infinity. Put $v_q=\nu_{R_q}/h_q$. Equations (2), (3) and (8) give

~~~math
   \|\nu_F\|^2\ll d Z,\quad \eta_F\ll1,\quad
   \|v_q\|^2\ll d U,\quad
         \eta_{R_q}/h_q\ll X U H^5=o(XH)
~~~

since $U H^4\ll J^{-1}$. Thus for sufficiently small fixed $c$,

~~~math
      \langle\nu_F,v_q\rangle\le-\tfrac12 d\ln q+O(d+d XH)
                           \le-c_1 d L,\qquad
      \langle v_q,v_{q'}\rangle\le C_1 d XH\quad(q\ne q')
~~~

for absolute $c_1,C_1>0$. Applying Cauchy–Schwarz to $\nu_F$ and $\sum_q v_q$ yields

~~~math
         L^2\ll Z(U/s+XH).
~~~

The constants here are independent of $c$ once $n$ is sufficiently large for that fixed choice. Since $ZXH=cL^2$, the last term can be absorbed. Now $s\asymp X/L$ gives (5).

Finally $Z\ll J\Delta$, (3) and (5) give $`H\Delta^2\min\{1,\Delta+B/d\}\gg u^3`$. The bound for the distinct factors gives $B\ll r^2 d\Delta$. This proves both estimates for $\Delta$ when $H\le J^{-1/2}$. For $H>J^{-1/2}$ use the first estimate of (1) proved above and $B\ll r^2d\xi$ from (2). The finite determinant bound keeps the height of the marked factor separate even when other factors supply most of $H_F$.
