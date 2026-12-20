# Translating only some sites in the sparse pressure

The pressure bound $\mathcal P(cH)\ll H^2$ holds when one projection contains both a part with controlled counts on multiplicative intervals and a part with small individual coefficients. Each part may carry a positive fraction of the squared norm. The projection can also change between scales. The application below permits a rotating grid missing a fixed fraction of its cells.

## A translation and a tail bound at any character

Write $\beta$ for a nontorsion algebraic unit, $H=\ln M(\beta)$ and $y_\xi$ for the angle of a Haar character of $\mathbb Z[\beta]$ evaluated at $\xi$. For a finite set $A$ of positive integers and $t>0$, write

~~~math
 G=\exp\left(t\sum_{j\in A}\cos y_{\beta^j}\right),\qquad
 F_A(t)=\mathbb E G,\qquad Q(\xi)=\mathbb E[G\cos y_\xi]/F_A(t).
~~~

Allow site zero as well in defining the pressure $\mathcal P(t)=\lim_{n\to\infty}n^{-1}\ln F_{[0,n)}(t)$. We use the [regular character bound and the pressure comparison (2)–(3)](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character), including monotonicity under increasing any nonnegative couplings.

**Lemma.** At a given $\xi$ take *any* real additive functional $\ell$ with $y=\ell(\xi)>0$ and put $v_j=\ell(\beta^j)$. Partition $A$ into $J,E$. Put $B=\sup_{j\in E}|v_j|$, zero on the empty set. For any $s>0$,

~~~math
 \boxed{\begin{aligned}
 Q(\xi)\le{}&
  t\sum_{j\in J}\left(1-\cos\frac{\pi v_j}{y}\right)
   \left[Q(\beta^j)+\frac{Q(\xi+\beta^j)+Q(\xi-\beta^j)}2\right]
 \\ &+2\exp\left(-sy/2+
 t\,\mathcal P'_+(t\cosh(sB))\sum_{j\in E}(\cosh(sv_j)-1)\right).
 \end{aligned}}                                                       \tag{1}
~~~

Both the functional and the partition may change with the label. At $sB\le1$ the positive part in the exponent is bounded by $`t s^2\mathcal P'_+(t\cosh(sB))\sum_{j\in E}v_j^2`$.

To prove (1), let $`G_*`$ have the angles in $J$ shifted by $\pi v_j/y$, leaving $E$ unchanged. Integrate $`(1+\cos y_\xi)G_*`$ against Haar probability, normalized by $F_A(t)$. The [finite translation calculation](finite-translations-and-log-free-overlap-on-a-nearly-complete-grid.md#the-capped-inequality) uses only $`G_*/G\ge1+\ln(G_*/G)`$ and reflection. Hence the result is at least $1+Q(\xi)$ minus the first line on the right of (1). The constant contribution $`\mathbb E G_*/F_A(t)`$ is at most one by nonnegative Fourier coefficients of the unshifted factors.

For the cosine contribution let $I_k(t)$ denote the Fourier coefficients of $e^{t\cos u}$. For $k\in\mathbb Z^A$ put

~~~math
 w_k=\frac{\prod_{j\in A}I_{k_j}(t)}{F_A(t)},\qquad
       X_k=\sum_{j\in A}k_j\beta^j,\qquad R_k=\sum_{j\in E}k_jv_j .
~~~

On $X_k=\xi$, additivity gives $\sum_{j\in J}k_jv_j=y-R_k$. Therefore

~~~math
   \frac{\mathbb E[G_*\cos y_\xi]}{F_A(t)}
        =-\sum_{X_k=\xi}w_k\cos(\pi R_k/y)
        \le\sum_{\substack{X_k=\xi\\ |R_k|>y/2}}w_k .                 \tag{2}
~~~

For either sign, $\sum_{X_k=\xi}w_k e^{\pm sR_k}$ is a Fourier coefficient divided by $F_A(t)$ after the imaginary shifts $\mp\mathrm i s v_j$ on $E$ only. Taking absolute values under the integral bounds it by the ratio of the partition functions with the couplings at $j\in E$ raised to $t\cosh(sv_j)$ and the original ones. All the Fourier series are absolutely convergent, including after these shifts. The logarithm of the ratio is at most the total increase in couplings times $`\mathcal P'_+(t\cosh(sB))`$, by monotonicity and the regular character bound. Applying the two exponential bounds to (2) proves (1).

A second estimate drops the term $Q(\beta^j)$ while changing the cap from quadratic to linear. With the same tail as in (1), we have

~~~math
 Q(\xi)\le t\sum_{j\in J}\min(1,2|v_j|/y)
           \frac{Q(\xi+\beta^j)+Q(\xi-\beta^j)}2
    +2\exp\left(-sy/2+
 t\,\mathcal P'_+(t\cosh(sB))\sum_{j\in E}(\cosh(sv_j)-1)\right).
~~~

Indeed $Q(\xi)=\sum_{X_k=\xi}w_k$. On the part $|R_k|\le y/2$, the triangle inequality gives $\sum_{j\in J}\min(1,2|v_j|/y)|k_j|\ge1$, since each $k_j$ is integral. Mark one factor using $|k|I_k(t)\le t(I_{k-1}(t)+I_{k+1}(t))/2$, obtained by differentiating the Fourier series and taking absolute values of the coefficients. Summing the resulting terms proves the bound. An advantage is that a comparison function for the character means need only handle neighboring labels.

## Mixing two kinds of projection coefficients

Set $T=\ln(e/H)$. Fix constants $a>0$ and $C\ge1$. Suppose that for every $S$ between a fixed sufficiently large $S_0$ and $2T$ there is an additive map $U:\mathbb Z[\beta]\to\mathbb C$ with $|U(1)|=1$, $r_j=|U(\beta^j)|\le1$ for $j\ge1$, and a partition of the positive integers into $J,E,L$ such that, for $D=S^{-1-a}$,

~~~math
 \begin{aligned}
  H\#\{j\in J: |r_j-y|\le uy\}
          &\le C(u+H) &&(y>0,\ 0\lt u\le1/2),
  \\ H\sum_{j\in E}r_j^2 &\le C,\qquad
                     \sup_{j\in E}r_j\le C S^{-2-2a},
  \\ H\sum_{j\in L}r_j^2 &\le C D^2 .
 \end{aligned}                                                        \tag{3}
~~~

Only the scales $S=2^k S_0$ through the first one reaching $T$ will be used. In particular one fixed partition and projection satisfying (3) at $2T$ suffice. The previous [finite translation theorem](finite-translations-and-log-free-overlap-on-a-nearly-complete-grid.md#a-projected-count-sufficient-for-the-bound) treated $E$ empty.

**Theorem.** For $H$ sufficiently small under (3), there is a fixed $c>0$ for which

~~~math
 \boxed{\displaystyle
         \mathcal P(t)\ll t^2,\qquad
     \ln F_I(t)\le |I|\left(t^2/4+O(t^3/H)\right)
             \qquad(0\lt t\le cH)}                                      \tag{4}
~~~

for every finite set $I$ of nonnegative exponents. The constants can depend on the fixed parameters. Thus the [overlap bound (3)](finite-translations-and-log-free-overlap-on-a-nearly-complete-grid.md#equal-lists) holds with the same range $h\le m$ there, giving an exponential estimate through a fixed multiple of $mH^2$.

### One scale

Use $p(\lambda)=\mathcal P(\lambda H)/H$ and $`M(\lambda)=p'_+(\lambda)`$. Choose $b>5+2a$. For some fixed small $\lambda_0>0$, suppose

~~~math
 M(\lambda_*)\le S^{-b},\qquad 0<\lambda_*\le\lambda_0,\qquad
 s=8S/D,\qquad \mu=\lambda_*/\cosh(8C S^{-a}).
~~~

We claim that for $0<\lambda\le\mu$,

~~~math
        p(\lambda)\le K\lambda^2(M(\lambda)/S+H)
                                 +K\lambda e^{-2S},                  \tag{5}
~~~

with fixed $K$. Take $t=\lambda H$, $\nu=1/(1+a)$ and $f(y)=\min(1,(D/y)^\nu)$ with $f(0)=1$. For $|U(\xi)|=y>D$ use (1) with $\ell$ the real component of $U$ in the direction $U(\xi)$. Use $J\cup L$ for the translated sites, restricting all sets to $A$. Since $sB\le8CS^{-a}$, the positive correction in (1) is

~~~math
          O(\lambda s^2 S^{-b})=O(S^{4+2a-b})=o(1).
~~~

The tail is therefore $O(e^{-2S}f(y))$ uniformly over $y>D$, by $sy/2=4Sy/D$.

For clarity, set $W$ to the largest of $M(\lambda)$, $H D^{-\nu}$, $e^{-2S}$ and $\sup_{\xi\ne0}Q(\xi)/f(|U(\xi)|)$. This is finite for finite $A$, since the first line of (1) is $O_A(y^{-2})$ for large $y$. The translated contribution is $O(\lambda W f(y))$. Indeed the $L$ sites cost $O(\lambda M(\lambda)D^2/y^2)$ except for a possible neighbor zero. There is at most one such neighbor among all sites. It costs $O(\lambda H)$ and requires $y\le1$. For $J$ apply the [multiplicative interval summation (8)](finite-translations-and-log-free-overlap-on-a-nearly-complete-grid.md#the-comparison-at-every-label), since $1-\cos(\pi v_j/y)\ll\min(1,r_j^2/y^2)$, and every nonzero neighbor has mean at most $\min(1,W f(|y-r_j|))$. This gives $O(\lambda W f(y))$ including the allowance $O(\lambda H)$ for $y\le2$.

For $y\le D$ and $\xi\ne0$ use $Q(\xi)\le M(\lambda)$. Taking the supremum and absorbing the term proportional to $\lambda W$ gives $W\ll M(\lambda)+H D^{-\nu}+e^{-2S}$. Apply (1) once more at $y=1$, where $f(1)=1/S$. This yields

~~~math
             Q(1)\ll\lambda(M(\lambda)/S+H)+e^{-2S}.
~~~

The boundary estimate $p(\lambda)\le\lambda\sup_A Q(1)+H\lambda^2/2$ proves (5).

### Passing to the next scale

For the first scale $S_0$ one may arrange $M(\lambda_0)\le S_0^{-b}$ by decreasing $\lambda_0$. Indeed $M(\lambda_0)\le p(2\lambda_0)/\lambda_0$ and the [unconditional inverse cube estimate (1)](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound) tends to zero after division by $\lambda_0$ as $\lambda_0\downarrow0$, uniformly for small $H$.

At any scale $S<T$ put $\lambda_{\rm next}=\mu/(1+S^{-1/2})$. By convexity and (5),

~~~math
 M(\lambda_{\rm next})\le\frac{p(\mu)}{\mu-\lambda_{\rm next}}
         \ll S^{1/2}(S^{-b-1}+H+e^{-2S})\le (2S)^{-b}
~~~

for sufficiently large $S_0$, since $H\le e^{1-S}$ here. The total loss in $\ln\lambda$ over all these steps, including the last passage to $\mu$, is bounded by

~~~math
        O\left(\sum_{k\ge0}((2^k S_0)^{-1/2}+(2^k S_0)^{-2a})\right).
~~~

Hence at the final $T\le S<2T$ there is a fixed interval $0<\lambda\le u$ on which (5) holds.

### The last scale

On $[u/2,u]$ the right side of (5) is at most $K\lambda^2 M(\lambda)/S+K_1H$ for a fixed $K_1$. Put $R=p-K_1H$. Then $R\le K\lambda^2 R'/S$ almost everywhere. Multiplying by the integrating factor $\exp(S/(K\lambda))$ and using absolute continuity gives

~~~math
            p(u/2)\le K_1H+p(u)\exp(-S/(Ku))\ll H ,
~~~

decreasing $u$ if necessary so $Ku\le1$. Consequently $M(\lambda)\ll H$ for $0<\lambda\le u/4$ by convexity. Use the full [finite translation bound (6)](finite-translations-and-log-free-overlap-on-a-nearly-complete-grid.md#the-capped-inequality) at $\xi=1$. Here $H\sum_{j\ge1} r_j^2\ll1$ by (3) and summation on dyadic intervals, and all neighbors are nonzero because $j\ge1$. Thus $Q(1)\ll\lambda M(\lambda)$ and the boundary estimate yields $p(\lambda)\ll H\lambda^2$. This proves the first part of (4).

On a slightly shorter interval $M(\lambda)\le p(2\lambda)/\lambda\ll H\lambda$. Inserting one site before a set of later ones and using $\cos^2 y_1=(1+\cos y_2)/2$ bounds the log increment by $tQ(1)+t^2(1+Q(2))/4+O(t^3)\le t^2/4+O(t^3/H)$. Translation of the exponents preserves the law. This proves the rest of (4).

## Grids missing a fixed fraction of their cells

Take $q\ge1$ and $`B\subseteq\{0,\ldots,q-1\}`$ with $|B|\ge c_0 q$ for fixed $c_0>0$. Suppose

~~~math
  \max_{1\le r\lt q}\frac1{|B|}
       \left|\sum_{b\in B}e^{2\pi\mathrm i rb/q}\right|
                           \ll T^{-2-2a}.                            \tag{6}
~~~

The maximum over an empty set is zero. Let the conjugates include distinct roots

~~~math
      z_b=e^{\mathrm i\theta+2\pi\mathrm i b/q}
              \exp((g/q)(-1+d_b)),\qquad
         b\in B,\quad g\asymp H,\quad
                     |d_b|\ll T^{-1-a}.
~~~

All constants are fixed. These assumptions imply (3), with no bound on $q$. To see this take $U$ to be the average of the evaluations at these roots. Set $D=(2T)^{-1-a}$. On the positive multiples $j=kq$ with $kg\le2\ln(1/D)$ use $J$. The [log derivative calculation](finite-translations-and-log-free-overlap-on-a-nearly-complete-grid.md#the-projection-on-the-rotating-grid) gives the count in (3) since $|d_b|\ln(1/D)=o(1)$ uniformly. Put the remaining multiples of $q$ into $L$, with $H$ times their squared sum $O(D^2)$ as there.

At $j=kq+r$ with $0<r<q$ split the projection into the unperturbed value and the error. After removing the common rotation the first is

~~~math
         u_j=e^{-(k+r/q)g}|B|^{-1}
                     \sum_{b\in B}e^{2\pi\mathrm i rb/q}.
~~~

It has supremum $O(T^{-2-2a})$ by (6), and $H\sum_{q\nmid j}|u_j|^2\ll1$ by Parseval and $|B|\gg q$. The errors $e_j$ have $H\sum_{q\nmid j}|e_j|^2\ll D^2$. Indeed the terms of positive degree in $d_b$ in the [same Parseval expansion (10)](finite-translations-and-log-free-overlap-on-a-nearly-complete-grid.md#the-projection-on-the-rotating-grid) give at each $k$ a Euclidean norm at most

~~~math
      \sqrt{q/|B|}\, e^{-kg}\left(e^{(k+1)g\max_b|d_b|}-1\right).
~~~

Assign sites with $|e_j|>|u_j|$ to $L$ and the others to $E$. This proves (3) at $2T$.

For example, the Fourier hypothesis (6) allows $B$ to consist of the squares including zero modulo any odd prime $q\ge T^{4+4a}$. Indeed the complete sum over $b^2$ has modulus $\sqrt q$ at each nonzero frequency by squaring the modulus and changing variables to the difference and sum of the two arguments. Counting the square residues once gives half that complete sum plus $1/2$. This is an example of the permitted cell sets. Existence of small-measure units with such conjugates is not assumed in the proof of (4).

The missing general step is to construct projections with (3), or an estimate replacing them, for arbitrary small-measure units.
