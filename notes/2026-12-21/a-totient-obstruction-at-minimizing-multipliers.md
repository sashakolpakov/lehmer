# A totient obstruction at minimizing multipliers

Use the same binary word for a reading and its reverse. More precisely, for $t=1,2$ define

~~~math
   S^{(t)}_m=\ln\left|
       \left\{\left(\sum_{i=0}^{m-1}\epsilon_i x^{(-1)^a i}\right)_{0\le a\lt t}:
                        \epsilon\in\{0,1\}^m\right\}\right| .
~~~

Here $x$ has order $r\ge b$ at a prime $p$ of bit length $b\ge n$, and $`s=S^{(1)}_n/n`$. Put $L=\ln\ln(3n)$ and $T=\ln(1/s)$.

## The bound and the two lengths

Suppose uniform exponential growth of ordinary binary sums fails. For each $n,b$ as above write $`s_{\min}(n,b)`$ for the minimum of $s$ and take **any** pair $p,x$ with $`s\le s_{\min}(n,b)+1/L`$. There is a set $\mathcal E$ of band indices with

~~~math
               \sum_{j\in\mathcal E}\frac{1}{\ln^2(2+j)}<\infty
~~~

such that, uniformly for $2^j\le n\lt 2^{j+1}$, $b\ge n$ and all these pairs as $j\to\infty$ outside $\mathcal E$,

~~~math
             \boxed{\displaystyle
                        s\varphi(r)\ge(2-o(1))\ln p .}                \tag{1}
~~~

In particular, for every fixed $K$ the minimizing order must eventually leave the entire region $\varphi(r)\le Kn$ on these bands. Up to index $J$ the exceptional set has size $o(\ln^2(2+J))$ by summing its tail.

If $s\varphi(r)=(2+o(1))\ln p$ along any such sequence, then **at this same multiplier**, uniformly over all $m\ge n$,

~~~math
       \boxed{\displaystyle
              S^{(t)}_m=(1+o(1))\min\{ms,t\ln p\},\qquad t=1,2 .}     \tag{2}
~~~

Thus the joint reading must keep growing after the first reading has reached nearly full log size. The argument below also gives a restriction on the prime factors of an integer resultant. We do not know whether the indicated boundary case occurs.

There is a second range for both conclusions, with **no minimization and no exceptional bands**. It suffices to take any sequence of eligible inputs with

~~~math
                  s\to0,\qquad  Ls^{4/3}/T\to0.                      \tag{3}
~~~

Here too (2) requires $s\varphi(r)\sim2\ln p$. For example, at every input with $r\ge b\ge n\to\infty$ and

~~~math
           \frac{\varphi(r)}{\ln p}\left(\frac{\ln L}{L}\right)^{3/4}
                 \longrightarrow\infty ,
~~~

we have (1). Indeed along a possible violation $s=O(\ln p/\varphi(r))$, so (3) holds. The [order-divisor interpolation (10)](../2026-12-16/exact-counts-on-doubling-cosets-and-the-order-divisors-of-a-slow-word.md#interpolation-at-every-order) gives the same constant in a range depending on the actual prime divisors.

## A bound for the whole resultant

Here and below $`H_P=\ln M(P)`$. Suppose $s\to0$, $s\varphi(r)=O(\ln p)$ and $P$ is a nontorsion monic irreducible unit polynomial with

~~~math
           P(x)=0\bmod p,\qquad H_P\le (1+o(1))s,\qquad
                   d=\deg P,\qquad dL=o(n).
~~~

Then

~~~math
      \boxed{\displaystyle
           2\ln p\le\ln|\mathop{\mathrm{Res}}(P,\Phi_r)|
                         \le\varphi(r)H_P+o(\ln p).}                 \tag{4}
~~~

The lower bound follows from [reciprocity at small log measure and the two modular zeros](../2026-12-16/exact-counts-on-doubling-cosets-and-the-order-divisors-of-a-slow-word.md#an-all-prime-bound-using-divisors-of-the-order). Indeed $x,x^{-1}$ are distinct, so multiplication by $P$ on the free integral quotient by $`\Phi_r`$ has determinant divisible by $p^2$. All resultants in (4) are nonzero since $P$ is nontorsion.

The elementary upper bound is $`\varphi(r)H_P+d\ln\|\Phi_r\|_1`$ where the norm sums absolute coefficients. Here $`\ln\|\Phi_r\|_1\le 2^{\omega(r)}\ln(2r+2)=r^{o(1)}`$ by truncating the Möbius product. When $r>n^4$ this already works. In fact $s\ge(\ln 2)/n$ and $s\varphi(r)=O(\ln p)$ give $\ln p\gg r^{1-o(1)}/n$ by the elementary totient bound $r/\varphi(r)\ll\ln\ln(3r)$.

Assume now $r\le n^4$. For a root $\alpha$ of $P$ let $d'=[\mathbb Q(\alpha^r):\mathbb Q]$ and $e=d/d'$. The reduction of $\alpha^r$ is one at a prime above $p$, and its log measure is $`rH_P/e`$ by absolute height. Thus

~~~math
               \ln p\le d'\ln 2 + rH_P/e ,
               \qquad e\ll r/\varphi(r)\ll L .
~~~

In particular if $d'\le n^{1/4}$ the elementary upper bound works again. This observation avoids replacing $P$ by a polynomial after norm descent.

For $d'>n^{1/4}$ use the [confluent Vandermonde construction (8)](../2026-12-16/exact-counts-on-doubling-cosets-and-the-order-divisors-of-a-slow-word.md#a-stronger-bound-from-twisting-a-short-polynomial). Set

~~~math
     k=\lfloor n^{1/8}\rfloor,\qquad
     \epsilon=\max\{n^{-1/32},\sqrt{dL/n}\},\qquad
     N=\lceil(1+\epsilon)k\varphi(r)\rceil .
~~~

There is a nonzero integral $F$ divisible by $`\Phi_r^k`$, of degree below $N$, with $`\ln\|F\|_1\ll k L/\epsilon`$. Indeed the log covolume of the lattice of fitting multiples is $O(k^2\varphi(r)L)$ by that calculation, since $`\sum_{\ell\mid r,\ \ell\ {\rm prime}}\ln\ell/(\ell-1)\ll L`$ and $\ln N=o(k)$. Its rank is at least $\epsilon k\varphi(r)$, giving the bound by Minkowski. In particular $`d\ln\|F\|_1/k=o(n)`$.

Take all $`B`$th roots of unity $\xi$ with

~~~math
                 B=r\Big/\prod_{\substack{\ell\mid r,\ \ell\ {\rm prime}
                                    \\ \ell\le\ln r/\ln\ln r}}\ell .
~~~

As in the [twist argument after (8)](../2026-12-16/exact-counts-on-doubling-cosets-and-the-order-divisors-of-a-slow-word.md#a-stronger-bound-from-twisting-a-short-polynomial), $B=r n^{-o(1)}$ and for every primitive $`r`$th root $\tau$ all but $o(B)$ twists make $\tau\xi$ primitive. The omitted small primes retain their full powers in the order of $\tau\xi$. For each remaining prime $\ell\mid r$ the fraction failing there is $1/\ell$, and their sum is $o(1)$ by Mertens' theorem through $2\ln r$ and the count of larger divisors that are prime.

For each conjugate $`\alpha_i`$ at most $N/d'=o(B)$ twists have $`F(\alpha_i\xi)=0`$. Indeed the number is the same for each conjugate by Galois symmetry, and taking one conjugate per distinct $`\alpha_i^r`$ gives mutually distinct products with the twists. Take the product $`J_F`$ of all **nonzero** values $`F(\alpha_i\xi)`$ over all conjugates and twists. It is a nonzero integer.

For every rational prime $\ell$, work in $`\overline{\mathbb Q}_\ell`$ and normalize $`v_\ell(\ell)=1`$. For each pair $(i,\tau)$ with $\tau$ primitive, at least $(1-o(1))B$ twists both survive and preserve primitivity of $\tau$. For fixed $i,\xi$ among the surviving evaluations, each such $\tau$ contributes $`k v_\ell(\alpha_i-\tau)`$ to the lower bound for $`v_\ell(F(\alpha_i\xi))`$ by divisibility by $`\Phi_r^k`$. All these contributions add even when distinct roots have the same reduction. Thus

~~~math
          v_\ell(J_F)\ge(1-o(1))kB\,
                             v_\ell(\mathop{\mathrm{Res}}(P,\Phi_r)).
~~~

The error is uniform in $\ell$. Summing with weights $\ln\ell$ and bounding the individual evaluations at infinity gives

~~~math
  (1-o(1))kB\ln|\mathop{\mathrm{Res}}(P,\Phi_r)|
        \le \ln|J_F| \le B\big(d\ln\|F\|_1+N H_P\big) .
~~~

This proves (4). In particular, at the boundary $s\varphi(r)\sim 2\ln p$ every such $P$ has $`H_P\sim s`$ and

~~~math
       |\mathop{\mathrm{Res}}(P,\Phi_r)|=p^2 c,\qquad
                         c\in\mathbb Z_{\ge1},\quad \ln c=o(\ln p).
~~~

For large inputs the only primitive $`r`$th roots modulo $p$ at which $P$ vanishes are $x,x^{-1}$, by the same determinant divisibility. This statement counts distinct residues, without requiring that the roots be simple modulo $p$.

## The degrees of all the possible factors

For a monic integer polynomial $G$ of degree $D$ with unit constant coefficient let $`T_G(w)`$ be the lattice of all fitting integer multiples in width $w\ge D$ and let

~~~math
       E_G(l)=\ln\det T_G(l+D)-lH_G
~~~

where determinants are covolumes in the span. By successive orthogonalization and Jensen, $`E_G`$ is nonnegative, nondecreasing and concave, with $`E_G(0)=0`$.

Here are the width and degree estimates needed in the rest of the proof. At any input with $s\to0$, use $\lambda=\ln\sqrt2$ and let $`D_0`$ be the codimension of the greatest-rank minimizer of

~~~math
                  \ln\det M+\lambda(n-\mathop{\mathrm{rank}}M)
~~~

over sublattices of the modular relation lattice. Put $`U=\ln p/(5D_0)`$. The [lift and fiber bound (9)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#a-modular-improvement-must-be-small) yield a nontorsion unit reducing to $x$, with the same minimizer at $\lambda$ and native rate $s'$ satisfying

~~~math
       1\le D_0\ll ns,\qquad s\le s'\le s+O(e^{-U})=(1+o(1))s.
~~~

For clarity, the part of that proof through its (9) needs only $s$ small. The binary comparison bounds the minimum by $48ns$, the full-rank trial costs at least $\ln p$, and the cost after padding and raising the threshold is at most $`48ns+2D_0 U\lt \ln p`$. The comparison with a minimizing rate is used later there.

Let $G$ be the primitive gcd of the rows at $\lambda$ with positive leading coefficient. By the [two-block estimates (1) and (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), it is monic with unit constant coefficient and contains the minimal polynomial of the lifted unit. Put $`X=n(s'-H_G)`$. Then

~~~math
          0\lt H_G\le s',\qquad
          1\le D=\deg G\le D_0,\qquad
          D_0 T+ E_G(n)\ll X.                                        \tag{5}
~~~

For every nontorsion irreducible factor $P$ of $G$ we have

~~~math
                          \deg P\ll X s^{1/3}/T.                      \tag{6}
~~~

Indeed at width $l=\lceil X/s'\rceil\le n$ we have $`\ln\det T_G(l+D)\ll X`$ by monotonicity in (5). Now use the [fourth-root estimate for every factor (6)](../2026-12-19/long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess) at that width. Its proof requires only (5) and $l/D\gg 1/s'$.

Under (3), $X\le ns'$ gives $(\deg P)L=o(n)$ by (6). Consequently (4) applies to the factor of the lifted unit whenever $s\varphi(r)=O(\ln p)$. It proves (1) in this range, which suffices by considering any sequence violating (1).

## Charging the exceptional bands

Now suppose uniform growth fails and let $`h_i`$ denote the least positive log measure through degree $2^i$. Then $`h_i\downarrow0`$ by the [ordinary minimum theorem](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). Put $`l_j=\lceil7\log_2 j\rceil`$. At the minimum in the stated band,

~~~math
                    s_{\min}(n,b)\le h_{j-l_j}+O(j^{-6}).                   \tag{7}
~~~

Indeed take a unit attaining $`h_{j-l_j}`$ of degree $d\le n/j^7$. As in the [uniform prime estimate](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#exact-comparison-and-the-exceptional-set), $d\ln(2d)=o(b)$ gives a degree-one prime above a rational prime of bit length $b$. The reduction has order at least $b$ since the norm of each of the first $b-1$ powers minus one has log absolute value at most $`d\ln 2+b h_{j-l_j}\lt (b-1)\ln 2`$. The embedding box estimate for the native word gives log count at most $`nh_{j-l_j}+O(d\ln(2n))`$. In fact at each conjugate $z$ use radius $`n\max(1,|z|)^n`$, with intervals or complex squares of diameter below one. No two distinct algebraic integers can share a product cell since the norm of their difference is a nonzero integer. Reduction cannot raise the count. This proves (7) uniformly for $b\ge n$.

In (5), $`H_G\ge h_{j+1}`$ since the lifted unit has degree at most $n$. Hence

~~~math
             X/n\ll s-s_{\min}(n,b)+h_{j-l_j}-h_{j+1}+j^{-6}+e^{-U}.
~~~

But $`ne^{-U}/D_0=(5n/\ln p)Ue^{-U}=o(1)`$, so (5) absorbs the last term. With $`\Delta_j=h_{j-l_j}-h_{j+1}+j^{-6}`$ we have

~~~math
          X/n\ll s-s_{\min}(n,b)+\Delta_j,\qquad
                 \sum_{j\text{ large}}\frac{\Delta_j}{\ln(2+j)}<\infty .
~~~

To see convergence expand the difference into adjacent drops of $`h_i`$. Each drop at a sufficiently large $i$ occurs at $O(\ln i)$ indices $j$ comparable to $i$, so its total weight is bounded. All drops sum to a finite number.

Exclude precisely the sufficiently large $j$ with $`\Delta_j\ln(2+j)>1`$, and any finite initial segment. This gives the claimed sum over $\mathcal E$. On every remaining band $L\asymp\ln(2+j)$. For $`s\le s_{\min}(n,b)+1/L`$ we have $s\to0$ by (7), hence by (6)

~~~math
                    (\deg P)L/n\ll s^{1/3}/T=o(1)
~~~

uniformly for **all** nontorsion factors $P$ of $G$. The proof of (1) now goes through as for (3).

In fact there is a quantitative separation from the minimum on these same bands. Consider **any** sequence of inputs on the retained bands with $s\to0$. For fixed $\eta,K>0$,

~~~math
 \begin{aligned}
    s\varphi(r)\le(2-\eta)\ln p
         &\quad\Longrightarrow\quad s-s_{\min}(n,b)\gg_\eta \frac{T}{L s^{1/3}},
    \\ \varphi(r)\le Kn
         &\quad\Longrightarrow\quad s-s_{\min}(n,b)\gg_K \frac{T^2}{L s^{4/3}} .
 \end{aligned}                                                        \tag{8}
~~~

Indeed for the marked minimal polynomial $P$ in the first case, $`(\deg P)L/n\gg_\eta 1`$, since a subsequence tending to zero would contradict (4). In the second case the [residue degree estimate (5)](ordinary-sums-near-the-totient.md#a-degree-estimate-retaining-the-residue-degree) gives $`(\deg P)L/n\gg_K T/s`$ using only residue degree at least one and $`H_P\le s'`$. That proof uses $n$ as bit length only in $\ln p\gg n$ and $p>n$, which hold also for $b\ge n$. Apply (6) in each case and use $`X/n\ll s-s_{\min}(n,b)+O(1/L)`$. Both lower bounds for $X/n$ dominate $1/L$ as $s\to0$.

## Growth of the two readings at the boundary

Assume $s\varphi(r)\sim2\ln p$ in either case. By (4) and (5) the marked minimal polynomial has log measure asymptotic to $s$, so $`H_G\sim s`$ and $X=o(ns)$. The order has $\varphi(r)\gg n/s$, hence no cyclotomic factor of $G$ can vanish at $x$. Indeed its index would be divisible by $r$ and its degree at least $\varphi(r)$. By (4) **every** irreducible factor of $G$ vanishing at $x$ has log measure asymptotic to $s$. All factors are reciprocal up to sign by the same small-measure criterion, so $G$ vanishes also at $x^{-1}$.

By (5) and concavity, $`E_G(w)\le (w/n)E_G(n)=o(ws)`$ for all $w\ge n$. The [recurrence estimate (8)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) bounds the log binary count modulo $G$ in width $w$ by

~~~math
                   wH_G+O(D+E_G(w))\le (1+o(1))ws .
~~~

Both readings factor through this quotient. Their trivial log bounds are $t\ln p$.

For the reverse inequality fix $0\lt \delta\lt 1/2$ and put

~~~math
          M=\lfloor (1-\delta)t\ln p/s\rfloor,\qquad
                       v=\frac{\delta t\ln p}{4D}.
~~~

In widths $M\le w\le M+D+1$ let $`\Lambda_w`$ be the integer relation lattice for the $t$ simultaneous readings. Minimize $`\ln\det B+v(w-\mathop{\mathrm{rank}}B)`$, taking greatest rank at ties, among

~~~math
                           T_G(w)\subseteq B\subseteq\Lambda_w .
~~~

The trial $`T_G(w)`$ gives cost at most $`wH_G+E_G(w)+vD\lt t\ln p`$ for large inputs, since $M/n\to\infty$ and $D=o(ns)$. This bound alone would not exclude a saturation index $p$ in the two-reading problem.

Under padding at either end the minimizers nest. Indeed the sum and intersection of two trials after padding are trials in the larger and smaller widths respectively, the product of covolumes cannot increase by orthogonal projection, and ranks add exactly. This proves nesting and uniqueness at greatest rank, as in the [constrained second minimization](the-binary-support-at-the-width-of-the-determinant-excess.md#two-minimizations-with-different-thresholds). The codimensions are at most $D$ and nonincreasing because shifting adds at least one rank. At two consecutive equal codimensions the minimizing span at the lower width $w$ consists of the fitting multiples of a monic divisor $R$ of $G$. Indeed it contains the fitting shifts of $G$ and therefore meets both ends. Its sum with its shift gains exactly one dimension. The [equal codimension argument](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension) then identifies the span by shifting a polynomial of least degree. Divisibility and monicity follow from $G$ in that span and Gauss's lemma.

If $R(x)\ne0$, then also $R(x^{-1})\ne0$ by reciprocity. The integral lattice in that span is $`T_R(w)`$, and its image in $`\mathbb F_p^t`$ is all of $`\mathbb F_p^t`$. For $t=2$ use $R,TR$ at the two distinct roots, and for $t=1$ use $R$ alone. Consequently its sublattice in the kernel has index $p^t$, contradicting the strict cost bound since $`\det T_R(w)\ge1`$. Thus $R(x)=0$, and $R$ contains a nontorsion factor $P$ with $`H_P\sim s`$.

Let $\pi$ project orthogonally off this minimizing span. Every rank-$`l`$ sublattice of $`\pi\Lambda_w`$ has determinant at least $e^{vl}$, by lifting a basis and adjoining it to the minimizer. This is an admissible enlargement and the determinant ratio is the projected covolume. In any one modular fiber of binary words of width $n\le m\le M$, pad to width $w$ and subtract one fixed word. The projected differences have length at most $\sqrt m$. Equal projections imply equal readings at a root of $P$. By the [weakly stable Gaussian fiber estimate (9)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#a-modular-improvement-must-be-small), the number of native readings in this fiber has log at most $O(m(1+v)e^{-2v})$. In using that proof the projected rank is at most $D\le m$. Since $`v\gg_\delta 1/s`$, this error is $o(ms)$.

At a root of $P$ the log binary count in width $m$ is at least $`mH_P`$. For a small count per bit this follows from the same [full gcd estimate (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), and otherwise from $`H_P\to0`$. Therefore $`S^{(t)}_m\ge(1-o(1))ms`$ simultaneously through $M$. Beyond $M$ use monotonicity, and then let $\delta\downarrow0$. This proves (2).

These arguments do not exclude slow growth at larger orders. In particular a shift to a multiplier of small totient that preserved the minimizing rate would have to evade (1).
