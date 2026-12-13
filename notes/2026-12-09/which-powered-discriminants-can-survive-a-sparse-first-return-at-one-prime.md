# Which powered discriminants can survive a sparse first return at one prime?

Let $n=\lfloor\log_2p\rfloor$ and fix $y\in\mathbb F_p^\times$ of order greater than $p^{1/3}$. Write $v=-n^{-1}\ln\Pr(W(y)=W'(y))$ for independent fair binary words of width $n$. Let $g$ be the first width where two distinct binary words give the same value. Suppose a signed return $F(y)=0$, after removing its initial zero coefficients, has span $m\le n$, weight $s$ and $m\le A(g-1)$ for a fixed $A\ge1$. This can be measured at the given multiplier using the ordinary word.

There is a constant $c_A>0$ with the following assertion. For sufficiently large $p$, if $v\ln(2s)$ is less than an absolute constant, there is a marked irreducible nontorsion unit factor $P$ of $F$, meaning $P(y)=0$ modulo $p$. Fix a root $\alpha$ and put $d=\deg P$. Define
```math
 B(P)=1+\max\{0,\ln(d/|\operatorname{disc}P|^{1/d})\}.
```
Then
```math
 v\ \ge\ c_A\max\left\{\frac{1}{s! B(P)},\ 
       \frac{1}{B(P)\max(s,B(P)\ln^2(2B(P)))}\right\}.                 \tag{1}
```
In particular, if every nontorsion marked factor of the measured signed polynomial has $|\operatorname{disc}P|^{1/d}\ge c d$ with $c>0$ fixed, then $v\gg_{A,c}1/s$. For bounded $s$ this is a uniform positive exponent for the ordinary support even when $g\to\infty$, $g=o(n)$. The factor test and the gap are at one prime. Taking the minimum of the right side in (1) over the finitely many candidate factors gives a computable lower bound, with the additional branch $v\gg1/\ln(2s)$ if the smallness hypothesis is omitted.

In the opposite direction, along any slow sequence $v\to0$ with $s$ fixed, this same marked source satisfies a discriminant restriction simultaneously at *all* powers of small measure, even when the indices vary with $p$. For $j\ge1$ let $P_j$ be the minimal polynomial of $\alpha^j$, let $d_j=\deg P_j$, and set $H_j=\ln M(P_j)$, where $M$ is Mahler measure. Whenever $s!H_j\to0$,
```math
            \frac{|\operatorname{disc}P_j|^{1/d_j}}{d_j}
                   \le \exp[-c_A/(s!H_j)] .                             \tag{2}
```
The argument in fact applies to varying $s$ if $v\ln(2s)$ is sufficiently small and $s!H_j\to0$. These discriminants are those of the power orders.

## Passing from the actual prefix to a determinant

For sufficiently small $v$, the observed-atom inverse gives a marked monic irreducible nontorsion unit $P$ with $H=\ln M(P)\ll v$ and $d\ll nv/\ln(2+1/v)$. Its root reduces to $y$ at a degree-one map on $\mathbb Z[\alpha]$. If $F(\alpha)\ne0$ then $p$ divides a nonzero integer of magnitude at most $s^d e^{mH}$, by bounding every conjugate in the norm. Since $m\le n$, this would require $v\ln(2s)\gg1$. Thus in the stated smallness range $P$ divides $F$. [Observed-atom inverse and bounded-weight norm test](how-larger-digit-tests-and-a-sparse-return-force-ordinary-binary-growth.md)

Put $u=g-1$. All $u$ original bits are injective at $y$, so all are injective at $\alpha$. More generally the $u_j=1+\lfloor(u-1)/j\rfloor=\lceil u/j\rceil$ positions $0,j,\ldots,(u_j-1)j$ are injective for every $j\ge1$. This property holds at the native source without any requirement that all modular collisions lift. For any nontorsion algebraic unit $\gamma$ of degree $D$ and log measure $L$, let $a_k$ be the number of its ordinary width-$k$ sums. Its asymptotic log-support rate is at most $L$, by the archimedean box upper bound $a_k\le(5k)^D e^{kL}$ and subadditivity. The discriminant estimate for the finite-width excess over this asymptotic rate gives, for every injective width $k$ at $\gamma$,
```math
 \frac{1}{D}\ln\frac{D^D}{|\operatorname{disc}(\gamma)|}
 \ \ge\ 2\frac{k}{D}(\ln2-L)-2\ln(4e(1+2k/D))-2L .                  \tag{3}
```
Here the discriminant denotes that of the minimal polynomial. In particular, if $L\le (\ln2)/2$, then $k/D\le C[1+\ln^+(D/|\operatorname{disc}(\gamma)|^{1/D})]$ with absolute $C$. This follows because the right-hand side of (3) is at least $c k/D$ as soon as $k/D$ exceeds a fixed constant. [Finite-width discriminant estimate, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/the-discriminant-in-the-loss-between-binary-word-lengths.md)

Use (3) at $\gamma=\alpha$, $k=u$. Set $R=m/d$, which is at least one since $P$ divides $F$. The observed span assumption gives $R\le A u/d\ll A B(P)$. Dobrowolski's sparse-factor lemma gives $H\gg 1/(s!R)$. The signed coefficient estimate also gives $R H\max\{s,R\ln^2(2R)\}\gg1$. Substituting the upper bound for $R$ into both estimates and using $H\ll v$ proves (1). If $v$ is already bounded below the claimed finite alternatives hold by reducing the constants. [Sparse-factor lemma](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3) · [Signed coefficient estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-many-signs-a-relation-of-bounded-relative-width-must-use.md)

For (2) write $e_j=[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]$, so $d_j=d/e_j$ and $H_j=jH/e_j$ by the conjugate product formula. As $u/d\ge R/A\gg_A1/(s!H)$, the native powered prefix above has
```math
           \frac{u_j}{d_j}\ge\frac{u e_j}{jd}\gg_A\frac1{s!H_j}.
```
If $s!H_j\to0$ this ratio tends to infinity. Apply (3) at $\gamma=\alpha^j$, $k=u_j$. Here $L=H_j\to0$, and the logarithmic error is $o(u_j/d_j)$ uniformly. This gives (2) at every such index, independent of field drops. More precisely the same inequalities prove (2) as soon as $s!H_j<c'_A$, with suitable positive absolute-in-the-sequence constants $c'_A,c_A$.

The result excludes a measurable class of sparse first returns. A proof of a gap for all eligible multipliers still requires a lower bound when the near-first returns are dense or their marked factors and small-measure powers have sufficiently small discriminants.
