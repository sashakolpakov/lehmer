# Full coverage with prescribed counts in every position class

## The cost of fixing the counts

For $n=2^j$, take an $n$-bit prime $p$ and an element $x$ of multiplicative order at least $n$. Put

~~~math
 A_v(x)=\sum_{i=0}^{v-1}\{0,x^i\},\quad S=\ln |A_n(x)|,\quad s=S/n.
~~~

Use [retained lengths](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds). Thus if $`s_j`$ is the minimum of $s$ at length $2^j$, assume $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, $`s_j\to0`$ and $`s\le(1+O(1/j))s_j`$. These are the near-minimizers we study when testing whether the rate can tend to zero.

Group positions $0,\ldots,v-1$ by their residues modulo $k$. Write $`m_a`$ for the number in class $a$. For integers $`b_a`$ let $`A_{v,k}(b)`$ be the set of ordinary binary sums at $x$ with exactly $`b_a`$ ones in class $a$, for every $`0\le a<k`$. Write $f$ for the first $v$ with $`A_v(x)=\mathbb F_p`$, and $`f_k`$ for the first $v$ with full coverage under the restrictions $`b_a=\lfloor m_a/2\rfloor`$.

Let $\alpha$ be the [lift at this input](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#paying-for-the-initial-lift), $P$ its minimal polynomial, $d$ its degree and $H=\ln M(P)$. Set

~~~math
 S_u=\ln|A_u(\alpha)|,\quad X=S-nH,\quad L=\ln(1/H),\quad Y=X/L.
~~~

Thus $H\sim s$, $`0<X\ll S/\ln n`$, $d\ll YH^{1/3}$ and $d\ln n=o(S)$. All constants can depend on the fixed tolerance in near-minimality.

**Theorem.** For a sufficiently small constant $c>0$, uniformly for $1\le k\le c f$,

~~~math
 \boxed{\begin{aligned}
 f&=(\ln p+O(X))/H,
 \\ k-O\big((Y+d\ln(f/k))/H\big)
       &\le f_k-f\le k+O(Y/H).
 \end{aligned}}                                                     \tag{1}
~~~

In particular at $k=\lfloor\theta f\rfloor$ for any fixed $`0<\theta<c`$, the delay is $`k+O_\theta(X/(HL))`$. For each sufficiently large fixed integer $r$, at width $v=n$ with $k=\lfloor n/r\rfloor$, even after fixing the count in each class to the rounded half,

~~~math
              \ln |A_{n,k}(b)|=(1-1/r+o(1))S .                     \tag{2}
~~~

Both $f$ and $`f_k`$ are defined using just the prime cycle. In particular one may impose a number of counts proportional to the word length. The theorem does not bound $f/n$ from above by an absolute constant.

We prove the following estimates, with $`c_0>0`$ sufficiently small. Assume

~~~math
     n\le v\le 2(\ln p)/H,\qquad 1\le k\le c_0 v,\qquad
     |b_a-m_a/2|\le 10^{-3}m_a,\qquad u=v-k .
~~~

Then, with $`B_u=\min(\ln p,S_u)`$,

~~~math
 \boxed{\begin{aligned}
 B_u-O(Y)&\le\ln |A_{v,k}(b)|\le B_u+d\ln(v/k)+O(Y),
 \\ S_u\ge\ln p+C Y&\quad\Longrightarrow\quad A_{v,k}(b)=\mathbb F_p .
 \end{aligned}}                                                       \tag{3}
~~~

The last assertion covers every residue for every indicated vector $b$. A logarithmic count estimate alone would allow missing residues.

## The upper estimate

We use the [saturation estimate (1)](one-saturation-threshold-for-every-ideal-and-every-alphabet.md#counting-every-residue-including-the-largest-fiber) and its proof. For $n/2\le t\le 2(\ln p)/H$, integer $q\ge1$ and $`Z_P(t)`$ the volume of the centered remainder cube in the power basis, they give

~~~math
 \ln |q A_t(x)|=\min(\ln p,S_t+d\ln q)+O(Y),\qquad
                  S_t=\ln Z_P(t)+O(Y).
~~~

Indeed their error $d+\sqrt{d Xs\ln(1/s)}+Xs$ is $O(Y)$. The angular [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) and $`E_P(n)\ll X`$ give $`E_P(t)\ll X`$ up to this upper endpoint, since $\ln(n/d)\ge L-O(1)$ and $\ln(t/n)\le L+O(1)$. Here $`E_P(l)`$ is log covolume of the first $l$ coefficient shifts minus $lH$. By [the volume bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) and the lower bound from the Gram determinant,

~~~math
                  S_t=tH+O(X).
~~~

We will also use the following lower bound for $t,t+l$ in this interval, $l\ge0$,

~~~math
          S_{t+l}-S_t\ge lH-O(d).                         \tag{4}
~~~

This follows from [preservation of the earlier count](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support).

The difference of two admissible words is divisible by $T^k-1$. The quotient has length at most $u$ and coefficients bounded by $\lceil v/k\rceil$ in absolute value, by taking partial sums in each class. Thus the constrained set lies in a translate of $`(x^k-1)qA_u(x)`$ with $q=2\lceil v/k\rceil$. This proves the upper bound in (3).

For the lower bounds put $B=T^k-1$. Its remainder records precisely the prescribed counts.

## Keeping the dimension small after fixing the counts

For a polynomial $F$ let $`\mathcal T_F(w)`$ denote the lattice of integral multiples in $w$ coefficient places and write $`D_F(w)=\ln\det\mathcal T_F(w)`$ for log covolume. For monic $F$ of degree $a$ with unit ends,

~~~math
          D_F(w)=(w-a)H_F+E_F(w-a),\qquad H_F=\ln M(F).
~~~

We need a stable multiple of $BP$. The degree $k$ by itself can be much larger than $S$. It is important to cancel the determinant of the $k$ count constraints.

Fix a sufficiently small absolute price $`0<\lambda<10^{-5}`$, then a sufficiently large constant $A$, and put $M=\lceil A(k+X/H)\rceil$. Take $`c_0`$ sufficiently small after $A$, so $2M/v$ is as small as needed below. At $M\le w\le 2M$ minimize log covolume plus $\lambda$ times codimension among sublattices of $`\mathcal T_{BP}(w)`$, taking greatest rank at ties.

The full lattice trial satisfies

~~~math
        D_{BP}(w)\le D_B(w)+D_P(w),\qquad
        D_B(w)=\tfrac12\sum_{i\lt k}\ln m_i(w)
                         \le(k/2)\ln(w/k).                           \tag{5}
~~~

Indeed the fitting lattices for $B$ and $P$ intersect in $`\mathcal T_{BP}(w)`$ by coprimality. Their sum has full rank since $w\ge k+d$, and integral covolume at least one. Apply the determinant inequality for sum and intersection. For the second assertion use complementary minors with the remainder map giving class totals, whose rows have disjoint supports of sizes $`m_i(w)`$.

This trial gives codimension less than $\delta M$ throughout, for an arbitrarily small fixed $\delta>0$. In detail, the trial cost divided by $M$ is $O((\ln A)/A+H+X/M+\lambda/A)$ by (5), and every integral lattice has covolume at least one. Take $A$ large after $\lambda$ and $\delta$.

By the [consecutive width argument](../2026-12-23/a-stable-recurrence-with-few-extra-roots.md#finding-a-stable-pair-of-widths) there is a width $w\in[M,2M)$ at which the minimizer is $`\mathcal T_G(w)`$ for a primitive integral $G=B R$ with $P\mid R$ and nonzero ends. This uses the saturated kernel of reduction modulo $BP$, valid since $B$ and $P$ are monic with unit ends. Put $a=\deg R$ and $g=w-k-a\ge M/2$.

Here the useful comparison is between the **nested** lattices for $R$ and $P$ at width $w-k$. Multiplication by $B$ carries them onto the fitting lattices for $G$ and $BP$ at $w$. Its operator norm is at most two. Extend an orthonormal basis for the smaller span to one for the larger. The additional $a-d$ vectors increase the volume expansion by a factor at most $2^{a-d}$, by orthogonalization. In particular

~~~math
       D_{BP}(w)-D_P(w-k)
            \le D_G(w)-D_R(w-k)+(a-d)\ln 2 .
~~~

Optimality against $BP$ therefore gives

~~~math
 \begin{aligned}
     D_R(w-k)&\le D_P(w-k)+(a-d)(\ln 2-\lambda)
             \\ &\le(w-k-d)H+O(X)+a\ln 2 .
 \end{aligned} \tag{6}
~~~

By Jensen, $`g H_R\le D_R(w-k)`$, also before monicity. Since $a\le\delta M$, (6) first gives $`H_R<\ln 2`$, forcing both ends to be units. Normalize $R$ to be monic. The power columns modulo $R$ contain $\lfloor(w-k)/a\rfloor$ disjoint unimodular bases. The determinant inequality for sums of Gram matrices and complementary minors give

~~~math
        \tfrac a2\ln\lfloor(w-k)/a\rfloor\le D_R(w-k).
~~~

Taking $\delta$ small absorbs $a\ln 2$ in (6), so $a\ll wH$ and then $`H_R\ll H`$. At the shorter shift length $l=\min(g,\lceil a/H\rceil)$ we have $l\gg a/H$ and $`lH_R=O(a)`$. Applying the same bases estimate at width $l+a$ yields

~~~math
            E_R(g)\ge E_R(l)\gg a L .
~~~

Subtract $gH$ in (6) and absorb the terms of order $a$. This proves

~~~math
       a\ll Y,\qquad E_R(g)+g(H_R-H)\ll X.                            \tag{7}
~~~

The constant in this last bound is independent of large fixed $A$, since $`E_P(w-k-d)\ll X`$ on the entire width range and the remaining term in (6) is at most $a\ln 2$. Thus $`H_R-H<H/2`$ on choosing $A$ large enough. By the [retained height comparison](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#paying-for-the-initial-lift), every nontorsion unit of degree at most $n$ has log measure at least $(1-o(1))H$. Hence $R=P C$ with $C$ a product of cyclotomic polynomials, possibly empty.

We need $C(x)\ne0$. For nonconstant $C$, the Sylvester determinant and Hadamard's inequality applied to its two blocks of rows give

~~~math
 \ln|\mathrm{Res}(P,C)|\le (a-d)H+E_P(a-d)+E_C(d)\ll X.
~~~

Indeed $`E_C(d)\le E_C(g)\ll X`$ by [cyclotomic removal (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) and (7). Thus the nonzero resultant has magnitude less than $p$, ruling out a common root there. Also $B(x)\ne0$, since the nonzero norm of $\alpha^k-1$ has logarithm at most $`kH+d\ln 2<\ln p`$ by smallness of $`c_0`$.

## The integer points in the prescribed slice

For a monic unit polynomial $F$ write $`V_F(t)`$ for its matrix of power columns on $t$ places and $`\mathcal K_F(t)=V_F(t)[-1/2,1/2]^t`$. We show that for some center $z\in\mathbb R^a$ and a fixed $\rho=0.005$, the prescribed sums contain

~~~math
       e_0(x)+ B(x)\{y(x):y\in\mathbb Z^a\cap(z+\rho\mathcal K_R(u))\}.
                                                                         \tag{8}
~~~

Here $y$ is read as a power-basis polynomial and $`e_0`$ is any one binary word with the prescribed counts.

Indeed take the real word $e$ constant on each class with entry its prescribed proportion. Then $`e-e_0=B h`$ for a real word $h$ of length $u$. Put $`z=V_R(u)h`$. For $y$ on the right choose $t\in[-\rho/2,\rho/2]^u$ with $`V_R(u)t=y-z`$. The real word $e+B t$ has remainder $`e_0+B y`$ modulo $G$ and lies coordinatewise within $0.001+\rho$ of $1/2$. This remainder is integral.

The [dual and endpoint bounds](../2026-12-23/a-stable-recurrence-with-few-extra-roots.md#the-dual-and-the-endpoint-projections) follow from optimality at $w$ for $G$, so the [oblique cube bound (3)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate) applies at $v$ since $w/v$ is sufficiently small. Subtract a relation in $`\mathcal T_G(v)`$ from an integral preimage of the same remainder to get within $1.47$ of the real word. Every resulting entry is an integer within $1.476$ of $1/2$, hence a bit. The counts are preserved since $B\mid G$, proving (8).

## Counting and covering with the smaller matrix

We now use only $`V_R(u)`$, of rank $a\ll Y$. Write $`K_*=\mathcal K_R(u)`$. Every column of $`V_R(u)`$ has leverage at most $2\lambda$. Indeed the recurrence rows for $R$ are contained in those for $G$ at the same width. The endpoint projection bound for $G$ applies since $u\ge2w+1$. Also the two adjacent exterior columns are linear combinations of the columns with squared coefficient norm at most $e^{2\lambda}-1$. This follows by orthogonalizing the end shift of $G$ and then reducing the relation modulo $R$.

Here are the precise two consequences of the [Lewis metric and shift argument (5)–(12)](../2026-12-23/binary-coverage-from-the-number-of-distinct-algebraic-sums.md#a-volume-bound-for-the-finite-quotient) needed for (8). They concern approximation in $\mathbb R^a$, so they require no rounding theorem for multiples of $R$.

* Every real point is within $`(\rho/2)K_*`$ of an integer point.
* If $`S_u\ge\ln p+C_1 a`$, every real point is within $`\rho K_*`$ of a point in **each** class of $\mathbb Z^a$ under evaluation at $x$.

To check this application, let $\Omega$ be the Lewis matrix there, with weights $`w_i\le2\lambda`$ by the leverage bound. For the full integer lattice in coordinates $\Omega^{-1/2}$ every dual rank-$`l`$ determinant is at least $(2\lambda)^{-l/2}$, by a nonzero integral minor. Thus the [covering estimate (5)](../2026-12-23/one-metric-for-all-alphabets-and-all-images.md#the-lattice-minimum-in-this-metric) proves the first assertion for sufficiently small fixed $\lambda$.

For the second assertion use the kernel of evaluation at $x$, of index $p$. In the notation of the shift argument take $`t=-c_2`$ for a sufficiently large fixed $`c_2`$. Its minimization over recurrence subspaces costs at most $`c_3 l`$ in passing to an invariant space corresponding to some monic divisor $F\mid R$ of degree $l$. More explicitly, by (7)–(9) there the minimum of log dual covolume minus $`c_2`$ times rank, including rank zero, is at least

~~~math
                h_w(V_F)-e(V_F)-(c_2+c_3)l .
~~~

Here $`V_F`$ in that argument denotes the row space, $`h_w`$ its weighted log covolume and $e$ the log index after projection. The kernel is shift invariant and the exterior column bounds above give the required shift estimate. For $P\nmid F$, $F(x)\ne0$ by the resultant test on $C$. Thus $`e(V_F)=0`$ and $`h_w(V_F)\ge(l/2)\ln(1/(2\lambda))`$. For $P\mid F$ the index term is $\ln p$ and $`h_w(V_F)\ge S_u-O(a)`$ by (10) there, since the $F$-remainder determines the algebraic reading. Both lower bounds suffice on choosing $\lambda$ small and $`C_1`$ large. The minimum is therefore zero. The same covering estimate now gives radius at most $\rho$ for the kernel, and translation gives all classes.

This proves full coverage in (3) by (8). For the lower count even below the threshold, take all binary remainders modulo $R$ at width $u$. They lie in a translate of $`K_*`$. Cover this body by $\exp(O(a))$ translates of $`(\rho/4)K_*`$ by maximal packing. One piece gives at least $`|A_u(x)|\exp(-O(a))`$ distinct values at $x$. Subtract one point in this piece and add an integer point within $`(\rho/2)K_*`$ of $z$. The new points all fit (8) without changing their number of distinct values. Since $B(x)\ne0$, the lower estimate of (3) follows from ordinary saturation at $u$.

## The first width with full coverage

The norm test or the original count shows $f>n$. By (3) for $k=1$ and $`S_t=tH+O(X)`$, we have $f\le(\ln p+O(X))/H$. Conversely $`S_f\ge\ln p`$, giving the first estimate of (1). In fact

~~~math
                    \ln p\le S_f\le\ln p+O(Y).
~~~

Otherwise (3) at $v=f-1$, $k=1$ would already give full coverage since two more positions cost at most $2\ln 2$. For $k\le c f$ take $c$ small compared with $`c_0`$. Apply (4) starting at $f$ and then (3) at $`v=f+k+\lceil C_2Y/H\rceil`$ with $`C_2`$ sufficiently large. This proves the upper bound on $`f_k`$ and puts it within the width range of (3). Since $`f_k\ge f`$, the upper count in (3) at $`f_k`$ gives

~~~math
          S_{f_k-k}\ge\ln p-d\ln(f/k)-O(Y).
~~~

If $`f_k-k<f`$, the lower increment in (4) up to $f$ now proves (1). Finally (2) follows by using $`S_{n-k}=(n-k)H+O(X)`$ in (3). The estimates measure the loss from the counting restrictions. A uniform lower bound for $H$ or $s$ remains open.
