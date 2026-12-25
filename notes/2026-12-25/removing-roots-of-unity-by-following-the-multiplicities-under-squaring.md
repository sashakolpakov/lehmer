# Removing roots of unity by following the multiplicities under squaring

## A bound for the size of a dissociated set

Let $p>2^{n-1}$ be an odd prime and let $x$ have order at least $n$ modulo $p$. Put

~~~math
 S=\ln\left|\sum_{j=0}^{n-1}\{0,x^j\}\right|,
 \qquad r=\max\left\{|I|: I\subseteq[0,n)\cap\mathbb Z,
                    \ \left|\sum_{j\in I}\{0,x^j\}\right|=2^{|I|}\right\}.
~~~

Here and below $`\log^* y`$ counts iterations of the natural logarithm until the value is at most one. For the first $w$ positions let

~~~math
 B_v(w)=\min_{M}\{\ln\det M+v(w-\mathop{\mathrm{rank}} M)\},
          \qquad u=\ln\sqrt2,\qquad B(w)=B_u(w).
~~~

Use Euclidean covolumes and sublattices of the integer kernel of evaluation at $x$ modulo $p$. Use the greatest rank in ties. Write $G_w$ for the primitive polynomial gcd of the rows at price $u$, with positive leading coefficient, when the minimizing lattice is nonzero.

Fix a sufficiently large absolute constant $C_0$. If $w_0=\lceil C_0 r\rceil\le n$, let $m$ be the largest multiplicity of a nontorsion root in $G_{w_0}$, with minimum value one. Otherwise put $m=1$. There is an absolute $C$ such that

~~~math
                 \boxed{\displaystyle
           S\le r\,(C m^2)^{1+\log^*(n/r)} .}                         \tag{1}
~~~

For bounded $m$ this improves the [triple logarithm loss](../2026-12-24/the-dissociated-rank-and-height-ratios-on-one-algebraic-line.md#the-bound-at-every-multiplier) when $n/r$ tends to infinity and that loss is used. The two estimates can be used together. There is no restriction on the number of factors at distinct heights, on ratios of those heights, or on the multiplicities of roots of unity. In particular the hypothesis $m=1$ concerns only the nontorsion part of one gcd.

The main estimate is local. At a width $w\ge w_0$ where the minimizing codimension stays the same at $w+1\le n$, put $X=B(w)$ and $s=X/w$. Then

~~~math
         \boxed{\displaystyle B_v(w)\ll m^2 X
                \qquad (u\le v\le s^{-1/3}\ln(1/s)).}                \tag{2}
~~~

The proof follows pairs of roots through squaring. A branch stops when the arriving multiplicity exceeds the available multiplicity. The number of steps until that happens separates the two ends of each pair being counted. This is how one can use a single estimate for all the paths together.

## A polynomial with only odd torsion orders

For a monic polynomial $U$ write $d_U=\deg U$, $H_U=\ln M(U)$ in Mahler measure notation, and $t_W(U)$ for the log Euclidean volume of its first $W-d_U$ coefficient shifts. Write $E_U(k)=t_{k+d_U}(U)-k H_U$. Both the volume in logarithms and the excess are nonnegative, nondecreasing and subadditive in the number of shifts by orthogonalization and Jensen's inequality.

Suppose $U$ is monic integral with unit constant coefficient, all its torsion roots have odd order, $W$ is sufficiently large compared with $d_U$ and $t_W(U)\le X$. Let $b_z$ count copies of $z$ in $U$, using zero elsewhere. Define

~~~math
 c_z=\sum_{y^2=z} b_y,\qquad
 J=\max\left(\{1\}\cup
               \left\{\frac{c_z}{c_z-b_z}:c_z>b_z\right\}\right).
~~~

At each torsion position $c_z=b_z$ since squaring permutes the primitive roots of every odd order with their multiplicities. Thus $J\le m+1$ if all nontorsion multiplicities are at most $m$.

**Lemma.** For every nontorsion root $\beta$ of $U$ there is a monic integral divisor $A$ of $U$, with no torsion roots, such that

~~~math
                 A(\beta)=0,\qquad t_W(A)\ll J^2 X .                \tag{3}
~~~

The factor $J$ measures a relative excess. It can be bounded even for arbitrarily large multiplicities. We have $d_U\ll X$ by [the two triangular minors](../2026-12-24/removing-torsion-by-minimizing-over-marked-divisors.md#a-divisor-at-one-odd-prime) and $WH_U\le 2X$.

## Densities for all positions and their squares

Work on the circle in turns, with normalized Lebesgue measure, kernel $V(t)=-\ln|2\sin(\pi t)|$ and positive semidefinite pairing $`\mathcal B(a,b)=\int(V*a)\,db`$. Write $`\|a\|^2=\mathcal B(a,a)`$. Let $\mu_z$ be the Poisson probability at the argument of $z$ with radius $\exp(-|\ln|z||)$, using a point mass at radius one. For a polynomial sum these measures over the roots with multiplicities.

We use the [cap and monotone increment formulas (5)–(9)](../2026-12-23/monotone-density-increments-at-all-cyclotomic-orders.md#monotonicity-at-a-fixed-cap). For a polynomial $P$ the maximum

~~~math
 \mathcal L_P(k)=\max_{0\le y\le k+d_P,\ \int y=d_P}
       \left(\mathcal B(\mu_P,y)-\tfrac12\|y\|^2\right)
       \in[E_P(k),E_P(k)+d_P/2]
~~~

applies at all shift counts used below. Splitting the optimizer for $U$ at cap $W$ one root at a time and averaging within copies gives nonnegative densities $z_a$ of mass one. They satisfy

~~~math
 \begin{gathered}
 V*(\mu_a-z_a)=h_a-e_a,\qquad h_a\ge0,\quad \int h_a=e_a,
 \\ Z=\sum b_a z_a\le W,\qquad
        \|Z\|^2+W\sum b_a e_a\ll X .
 \end{gathered}                                                       \tag{4}
~~~

The last estimate uses the formula for the optimum and $W-d_U\ge W/2$.

Let $T$ push a measure forward by doubling, so $T\mu_a=\mu_{a^2}$. The identity $V(t)+V(t+1/2)=V(2t)$ gives $`V*Ty=2T(V*y)`$ for densities, and $`\|Ty\|^2\le2\|y\|^2`$ by Fourier series. Use one common density at each position of the union of the two root lists,

~~~math
 d_a=b_a+c_a,\qquad
       \omega_a=\frac{b_a z_a+\sum_{x^2=a}b_x Tz_x}{d_a}
                         \qquad(d_a>0),
~~~

omitting zero terms. Therefore

~~~math
 \begin{gathered}
 V*(\mu_a-\omega_a)=g_a-\epsilon_a,\qquad
                g_a\ge0,\qquad\int g_a=\epsilon_a,

       \\ \sum d_a\omega_a=Z+TZ\le 2W,\qquad W\sum d_a\epsilon_a\ll X .
 \end{gathered}                                                       \tag{5}
~~~

For a real vector $l$ on the union write $\omega(l)=\sum l_a\omega_a$. We have

~~~math
             \|\omega(b)\|^2+\|\omega(c)\|^2\ll X .                  \tag{6}
~~~

Indeed $`V*(Z-\omega(b))`$ has $L^1$ norm $O(X/W)$ by (4)–(5) and the difference of densities has sup norm at most $3W$. Thus $`\|Z-\omega(b)\|^2\ll X`$. Use $\omega(c)=Z+TZ-\omega(b)$ for the second estimate.

## Pair estimates with a single error budget

Use a splitting field and let angle brackets denote averaging over its automorphisms. For each automorphism construct the densities at the embedded roots, with any ordering of the increments. Define the positive semidefinite matrix

~~~math
       K_{ab}=\left\langle\mathcal B(\omega_a,\omega_b)\right\rangle ,
~~~

where the subscripts on the right follow the embedding. All multiplicity vectors used below are invariant under the permutation of root labels. Write $K(l,j)=\sum l_a j_b K_{ab}$. We claim

~~~math
 \begin{aligned}
  \sum_{a\ne b}d_a d_b(K_{ab})_+ &\ll X,
  \\ \sum_{a^2\ne b^2} b_a b_b (K_{a^2,b^2}-K_{ab})_+ &\ll X .
 \end{aligned}                                                       \tag{7}
~~~

In the second sum both original roots are in $U$.

For distinct $a,b$, before averaging, the folded resultant inequality and (5) give

~~~math
 \mathcal B(\omega_a,\omega_b)
 \le \ln^+|a|+\ln^+|b|-\ln|a-b|+
                  \epsilon_a+\epsilon_b .
~~~

In fact replacing a density by its root measure on the right costs at most its error against a probability, by $g\ge0$. The average of $\ln|a-b|$ is nonnegative by integrality. Summing the remaining terms with weights $d_a d_b$ proves the first bound since the two lists have total log measure $3H_U$. The same argument applies with the second density translated by half a turn when $a\ne-b$, using $a+b$.

Now

~~~math
 \mathcal B(T\omega_a,T\omega_b)=
         \mathcal B(\omega_a,\omega_b)
           +\mathcal B(\omega_a,\omega_b(\,\cdot-1/2)).
~~~

To replace $T\omega_a$ by $\omega_{a^2}$, the potential of their difference in that order of replacement is

~~~math
       V*(\omega_{a^2}-T\omega_a)
                = 2Tg_a-g_{a^2}-2\epsilon_a+\epsilon_{a^2}.
~~~

Its $L^1$ norm is at most $4\epsilon_a+2\epsilon_{a^2}$. Test against $T\omega_b$ and then do the second replacement against $\omega_{a^2}$. The sums of both testing families with the original weights $b$ are bounded by $2W$, by (5) and the definition of $c$. Thus the sum of absolute replacement errors with weights $b_a b_b$ is $O(X)$. The half-turn estimate proves the second line of (7). All the replacements here are against densities, so close pairs of roots need no separation assumption.

## Stopping at the first excess

At an original root $a$ let

~~~math
       \tau(a)=\min\{j\ge1:c_{a^{2^j}}>b_{a^{2^j}}\},
~~~

with the minimum of the empty set equal to infinity. This is infinite on torsion. It is finite elsewhere, since successive squares are distinct there and the first square outside the support has a positive incoming count. Set $t=\tau(\beta)$ and let $A$ retain all $b_a$ copies of each root with $\tau(a)=t$. This is a Galois invariant selection and proves all the algebraic assertions of (3).

Start one ordered pair $(a,b)$ of weight $b_a b_b$ for each root in the selection and each original root outside it, in that order. Square both entries until the first excess at either entry. Before stopping, their remaining times are unequal, and the first is exactly $t-j$ after $j$ steps. Thus their next squares are distinct, including at the stopping step since exactly one entry stops.

At any one stage the weight arriving at a continuing pair $(y,z)$ is at most $b_y b_z$. This follows by induction since the sum of the preceding bounds is at most $c_y c_z$ and neither entry has an excess. Each continuing pair is used at just one stage, as its first remaining time determines $j$. Consequently the second line of (7) bounds by $O(X)$ the total loss in transporting the weights $-K_{ab}$ to the stopping pairs.

At a stopping pair write $y$ for the entry with $c_y>b_y$ and $z$ for the other. Its arriving weight is at most $c_y b_z$ for each of the two possible orders. When the first entry stops the stage is $t$. When the second stops the stage is determined by the remaining time of the first. This is why one can sum over the stopping pairs without a factor depending on the longest path.

For the cost at these pairs put

~~~math
         l=c-(1+1/(2J))b=l_+-l_- .
~~~

The positive and negative parts have disjoint supports. At the two entries above we have $`c_y\le2J(l_+)_y`$ and $`b_z\le2J(l_-)_z`$. By (6) and positive semidefiniteness,

~~~math
        -2K(l_+,l_-)\le K(l,l)\ll X .
~~~

The first line of (7) bounds the positive terms of $K(l_+,l_-)$ by $O(X)$ since both vectors are bounded by $2d$ entrywise. Hence

~~~math
 \sum_{c_y>b_y,\ c_z\le b_z}c_y b_z(-K_{yz})_+\ll J^2 X .
~~~

Let $a'$ be the vector of retained multiplicities. The transport just proved gives $-K(a',b-a')\ll J^2 X$. Dropping the nonnegative quadratic term for $b-a'$ in the expansion of $K(b,b)$ yields

~~~math
                   K(a',a')\ll J^2 X .                              \tag{8}
~~~

At each embedding test the maximum for $A$ at cap $W$. For any admissible density $y$,

~~~math
 \mathcal B(\mu_A,y)-\tfrac12\|y\|^2
 \le \mathcal B(\omega(a'),y)-\tfrac12\|y\|^2
              +W\sum a'_z\epsilon_z
 \le \tfrac12\|\omega(a')\|^2+O(X)
~~~

by (5) and completing the square. The polynomial $A$ is integral and the maximum is independent of the embedding. Averaging gives $E_A(W-d_A)\ll J^2 X$ by (8). Since $H_A\le H_U$, this proves (3).

## Preparing the polynomial at the prime

The [binary comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and the [binary Sauer bound](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#a-weighted-bound) imply

~~~math
                 S\le 2 B(n),\qquad
             B(w)\le48r\ln(\mathrm e w/r)\quad (r\le w\le n).        \tag{9}
~~~

In particular $B(w)/w$ is sufficiently small at and after $w_0$. The optimizer there must be nonzero, since the cost of that trial is $uw$. By the [shift inclusions](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) the codimension is nonincreasing and $G_{w+1}\mid G_w$. Call a width regular when the codimension is unchanged at the next width.

Fix a regular width $w\ge w_0$ and set $G=G_w$, $D=\deg G$. By the [prime lift at this width](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) the optimizer is also the greatest-rank optimizer for a nontorsion algebraic unit $\alpha$ reducing to $x$. Here $p>2^{w-1}$ and the order is at least $w$. The consecutive-width argument in the shift inclusions shows that the optimizer consists of all fitting integer multiples of $G$. Indeed the span is the space of multiples, and saturation in that space follows at $\alpha$. We have $G(\alpha)=0$, $G$ monic with unit constant coefficient and

~~~math
       X=t_w(G)+uD,\qquad D/w\le s/u,\qquad
       f\ll Xs^{1/3}/\ln(1/s),                                     \tag{10}
~~~

where $f$ is the total nontorsion degree with multiplicities by the [height-independent degree estimate](../2026-12-24/the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part). By divisibility each nontorsion multiplicity is at most $m$.

Write $G(T)=P(T^R)$ with $R$ the greatest possible power of two and $\gamma=\alpha^R$. We claim that $P(-\gamma)\ne0$. Otherwise $G$ vanishes on all $2R$ roots of $T^{2R}=\alpha^{2R}$. Every member of the optimizer vanishes there too, so retaining any one residue class modulo $2R$ gives a relation at $\alpha$, by Fourier inversion on these roots. This coordinate projection takes the optimizer into itself. Indeed if its image projected off the optimizing span had positive rank $j$, its covolume would be strictly greater than $e^{uj}$ by optimality and the tie rule. Yet the map is a contraction on the corresponding rank-$`j`$ orthogonal quotient of the optimizer, whose covolume is at most $e^{uj}$ by comparison with its kernel. Saturation now gives the inclusion. Applied to $G$ itself, every nonzero component must be a multiple of $G$ of degree at most $D$, so the constant coefficient forces all exponents to be divisible by $2R$. This contradicts maximality.

At $y\ne0$ put the larger and smaller of the two multiplicities of $P$ above $y$ under squaring into polynomials $L_0,L_1$ respectively. Both are monic integral by conjugacy. Put

~~~math
       U=L_0/L_1,\qquad W=\lfloor w/(2R)\rfloor .
~~~

Then $U(\gamma^2)=0$, all its nontorsion multiplicities are at most $m$, and its nontorsion degree is at most $f/R$. Its torsion orders are odd. Indeed opposite square roots of any root of unity of even order are primitive roots of the same order and have equal multiplicities in $P$.

Splitting the shifts into classes modulo $R$, then [interleaving the two powered layers](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials), gives

~~~math
     t_W(L_0)+t_W(L_1)\le t_{2W}(P)
                  \le t_{\lfloor w/R\rfloor}(P)\le X/R .
~~~

All degrees here are at most $D/R$, small compared to $W$. We spell out the quotient bound since volume need not be monotone on divisors. Let $k=\lfloor W/2\rfloor$. The maxima for $L_i$ at $k$ shifts are $O(X/R)$ using (10). Write $\nu$ for the optimizer for $U$ at $k$ shifts. Adding the constant $d_{L_1}$ to $\nu$ gives an admissible test for $L_0$ at $k$ shifts and leaves its energy unchanged. Thus

~~~math
 \mathcal L_U(k)\le \mathcal L_{L_0}(k)-\mathcal B(\nu,\mu_{L_1})
     \le \mathcal L_{L_0}(k)
           +2\sqrt{\mathcal L_U(k)\mathcal L_{L_1}(k)}
           +d_U\mathcal L_{L_1}(k)/k .
~~~

The last step uses (4) for $L_1$ at its own cap and Cauchy–Schwarz. Absorb the square root. Since $WH_U\le WH_{L_0}\ll X/R$, subadditivity gives $t_W(U)\ll X/R$.

Apply (3) at $\beta=\gamma^2$. The polynomial $F(T)=A(T^{2R})$ has no torsion roots, vanishes at $\alpha$ and therefore at $x$ after reduction, and satisfies

~~~math
          d_F\le 2f,\qquad
          t_w(F)\le 2R\,t_{W+1}(A)\ll m^2 X .                       \tag{11}
~~~

Indeed each residue class has length at most $W+1$ and one extra shift at most doubles the volume in logarithms. Testing with the fitting shifts of $F$ gives $B_v(w)\le t_w(F)+v d_F$. Equations (10) and (11) prove (2). The same proof allows replacing $m^2$ there by the actual $J^2$ of $U$.

## Passing through the widths

For $8192r\le w\le N\le n$ the [dual sampling comparison (9)](../2026-12-19/a-linear-error-on-the-initial-block-by-dual-sampling.md#comparing-every-longer-initial-block) on the first $N$ positions gives

~~~math
             B(N)\le B_{u+\frac12\ln(N/w)}(w)+O(r).                 \tag{12}
~~~

The dissociated size of any prefix is at most $r$. For a regular $w\ge w_0$ write $z=w/r$. If $w\le N\le\min(n,r\exp(z^{1/4}))$, then (9) gives $s\le48\ln(\mathrm e z)/z$ and

~~~math
            u+\tfrac12\ln(N/w)\le u+\tfrac12 z^{1/4}
                             \le s^{-1/3}\ln(1/s)
~~~

for $C_0$ large enough. Thus $B(N)+r\le C_1m^2(B(w)+r)$ by (2) and (12).

Start with a large absolute $a_0$ and put $a_{i+1}=\exp(a_i)$, $Z_i=a_i^8$. Choose $Z_0\ge 2C_0$. In each range $[r Z_i,2r Z_i]$ with $2r Z_i\le n$ choose one regular width. Such a width exists strictly below the upper endpoint by (9), since at the first integer the codimension is at most $B(w)/u=o(w)$ as $Z_i$ grows, and each strict drop costs at least one dimension. The first chosen width has $B(w)=O(r)$. If no range fits, (9) already gives (1).

From each chosen width take $N$ to be the next one or finally $n$. We have $N/r\le2 Z_{i+1}\le\exp(Z_i^{1/4})$. The number of chosen widths is at most $`1+\log^*(n/r)`$ since $a_i\le n/r$ at each one. Iteration proves (1), enlarging the absolute constant to absorb the initial and final factors. In fact the factors $m^2$ can be replaced at successive widths by their individual $J^2$.

The argument does not bound $J$ uniformly. It also pays a constant at each change of width even when $m=1$. Thus (1) does not establish $r\gg S$ or a positive uniform exponent for the binary count.
