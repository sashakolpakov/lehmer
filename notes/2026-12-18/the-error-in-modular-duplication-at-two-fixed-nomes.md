# The error in modular duplication at two fixed nomes

Let $N$ be 2 or 31 and let $S$ be any subset of the positive integers prime to $N$. For $0<q<1$ put

~~~math
 U_S(q)=q^{1-N}\prod_{m\in S}(1-q^m)^{24},\qquad
 B_N(q)=\frac{\Delta(z)}{\Delta(Nz)},\qquad q=e^{2\pi iz}.
~~~

The full set $S_0$ gives $U_{S_0}=B_N$. Define the positive real branch of the degree-two modular correspondence by $\mathcal H_N(B_N(q))=B_N(q^2)$. At the single nome $q=1/64$, the signed error

~~~math
 D_N(S)=\ln\mathcal H_N(U_S(q))-\ln U_S(q^2)
~~~

determines the first index at which any two selectors differ. If $M$ is their first disagreement, with $M\in T$ and $M\notin S$, then

~~~math
                  22\,64^{-M}\lt D_N(S)-D_N(T)<50\,64^{-M}.             \tag{1}
~~~

This holds for arbitrary later decisions and for infinite selectors. In particular $D_N(S_0)=0$, and for any proper subset the first missing allowed index is $\lceil-\log_{64}D_N(S)\rceil$. An arbitrarily late omission can give an arbitrarily small positive error at these fixed nomes.

## A comparison using only rational functions at level two

For $q=1/64$ put $u=U_S(q)$ and $v=U_S(q^2)$. The simpler error

~~~math
             E(S)=\ln\frac{(u+16)^3 v^2}{u(v+256)^3}                 \tag{2}
~~~

also satisfies (1), with $E$ in place of $D_N$, when $N=2$. Thus the single inequality $(u+16)^3v^2\le u(v+256)^3$ forces $S$ to contain every odd index.

For the arithmetic application let $G_j$ minimize $2^{\deg P}\lVert P^{[j]}\rVert_1$ over minimal polynomials of nontorsion algebraic units, with powered roots counted with multiplicity and the coefficient one-norm. Fix $0<s\le\ln2$ and take $S$ to be the odd $m$ with $G_m\ge e^{sm}$. Then (2) vanishes precisely when all those units have log Mahler measure at least $s$. Indeed each candidate of degree $d$ and log measure $H$ has score between $2^d e^{mH}$ and $4^d e^{mH}$. If $H<s$, this candidate misses the threshold for all sufficiently large odd $m$. Proving the displayed one-sided inequality for the minimizing scores at any one such $s$ would give a positive gap.

At level 31 take $S$ to consist of the indices at which $G_{4096m}/1024$ is odd. The selector theorem gives $S=S_0$ precisely when the degree-ten benchmark is minimal. Formula (1) applies directly to these original bits. [Original selector theorem](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Level-two score bounds](fricke-reciprocity-on-pairs-of-inverse-residues.md#which-arithmetic-selectors-this-tests) · [Algebraic relation for the sixth root of the level-31 benchmark unit](../2026-12-16/a-symmetric-modular-equation-for-the-first-drop-product-and-its-square-argument.md)

For this arithmetic selector an omission produces exactly one real nome $0<t<1$ at which the ratio inside the logarithm in (2) is one. It is algebraic irrational and lies strictly between $e^{-\pi}$ and $1/16$. Its displacement from $e^{-\pi}$ is of order $e^{-\pi M}$. In particular, agreement at any one rational nome proves the threshold. The last section establishes this on the entire real interval.

## A uniform tolerance near the other cusp

At level two use the ratio in (2) before taking its logarithm. At any real $0<t<1$ set
~~~math
 R_S(t)=\frac{(U_S(t)+16)^3\,U_S(t^2)^2}{U_S(t)\,(U_S(t^2)+256)^3}.
~~~
The full odd set has $R_S(t)=1$ identically. For the arithmetic selector at any fixed threshold $s$, let $M$ be the first missing odd index, if it exists. Then for every real $W\ge M$,
~~~math
             R_S(e^{-1/(16W)})<2^{-12(M-1)}.                         \tag{3}
~~~
In particular, a lower bound of $1/2$ at one such height certifies that every odd index through $W$ survives. A lower bound of $1/2$ along any unbounded sequence of heights would prove a positive gap for this $s$. The required tolerance is independent of the width of a hypothetical first failure.

Indeed a candidate below the threshold at $M$ has $M(s-H)>d\ln 2$. At any $m\ge2M$ its upper score bound $4^d e^{mH}$ is strictly below $e^{sm}$. Thus $S$ is contained in $[1,2M)$ and contains all $(M-1)/2$ odd indices below $M$. In particular $k=|S|\ge1$ because $G_1\ge2$. At the height in (3), each selected index satisfies $t^m\ge e^{-1/8}$, giving $(1-t^m)(1+t^m)^2<1/2$. The product factors exactly as
~~~math
 \frac{U_S(t^2)^2}{U_S(t)}
       =t^{-3}\prod_{m\in S}\big[(1-t^m)(1+t^m)^2\big]^{24}.
~~~
Also $U_S(t)\le t^{-1}<2$ and $U_S(t^2)>0$. The remaining multiplicative factor is at most $(18/256)^3$, and $t^{-3}\le e^{3/16}$. Together these give $R_S(t)<2^{-24k}\le2^{-12(M-1)}$.

The order of vanishing at this cusp also recovers the number of surviving widths. For finite nonempty $S$,
~~~math
 R_S(t)\sim 2^{48k-12}\left(\prod_{m\in S}m\right)^{24}(1-t)^{24k}
 \qquad(t\uparrow1).
~~~
This follows by using $1-t^m\sim m(1-t)$ in both products. Hence even a positive limsup of $R_S(t)$ as $t\uparrow1$ would suffice. Formula (3) gives a finite-height version with an explicit threshold. At $s=\ln(1001/1000)$, the proved prefix through $10^{12}$ gives $k\ge5\cdot10^{11}$ on the finite branch. Even a lower bound $R_S(t_j)\ge c(1-t_j)^{10^{13}}$ with $c>0$ along some $t_j\uparrow1$ would suffice at this threshold. [Unconditional prefix at this threshold](../2026-12-16/an-explicit-trillion-coefficient-prefix-at-an-ordinary-score-threshold.md)

## Why later coefficients cannot cancel the first disagreement

The positive function $B_N$ decreases strictly from infinity to zero on $(0,1)$. This follows from the product, already using the factor $1-q$ at the right endpoint. The branch $\mathcal H_N$ is therefore uniquely defined and increasing on the positive reals. It is algebraic over $\mathbb Q(X)$ because $B_N(q)$ and $B_N(q^2)$ are nonconstant rational functions on $X_0(2N)$ defined over $\mathbb Q$.

Write $a=N-1$ and $`L_N(t)=\sum_{m\ge1,\,N\nmid m}mt^m/(1-t^m)`$. The negative logarithmic derivative of $B_N$ with respect to the nome is $a+24L_N(t)$. At any argument $X\ge B_N(q)$ write $X=B_N(t)$, so $t\le q$. Since $0\le L_N(t^2)\le L_N(t)\le q/(1-q)^3$, we have

~~~math
 \frac{2a}{a+24q/(1-q)^3}\le
 \frac{d\ln\mathcal H_N(X)}{d\ln X}
 =\frac{2(a+24L_N(t^2))}{a+24L_N(t)}\le 2 .
~~~

For $q=1/64$ the left bound exceeds one even at $a=1$. Every $U_S(q)$ is at least $B_N(q)$.

Let $\delta(t)=\ln U_S(t)-\ln U_T(t)$. The first differing term contributes $24[-\ln(1-t^M)]$ positively. Bound the rest in absolute value using $-\ln(1-w)\le w/(1-w)$. For $0<t\le1/64$ this gives

~~~math
 24t^M\left(1-\frac{t}{(1-t)^2}\right)
       \le\delta(t)\le\frac{24t^M}{(1-t)^2}.
~~~

The bounds are positive at both nomes. The mean value theorem therefore places the difference of the two duplication errors between $\delta(q)-\delta(q^2)$ and $2\delta(q)$. Dividing by $q^M$ gives a lower bound of $24(1-q/(1-q)^2-q/(1-q^2)^2)>22$ and an upper bound of $48/(1-q)^2<50$. This proves (1).

For (2) use the classical parametrization $j(z)=f(B_2(q))$ and $j(2z)=g(B_2(q))$, where $f(v)=(v+256)^3/v^2$ and $g(u)=(u+16)^3/u$. Thus $E(S_0)=0$. The product gives $B_2(t)\ge t^{-1}\exp(-24t/(1-t)^2)$. In particular $u>32$ and $v>512$ for every selector at the two stated nomes. The logarithmic derivatives are $2-48/(u+16)\in[1,2]$ and $1-768/(v+256)\in[0,1]$. The same comparison by $\delta(q)-\delta(q^2)$ and $2\delta(q)$ proves (1) for (2). [Maier, modular parametrization of the degree-two isogeny](https://arxiv.org/pdf/math/0611041#page=4)

An earlier estimate at Fricke-related points also detects a first disagreement, with a sign that depends on the index. Here every first omission has the same sign, including at level 31. [Fixed-prime Fricke comparison](../2026-12-17/all-prime-fricke-lower-bounds-from-ordinary-binary-subset-counts.md)

Two arithmetic estimates would suffice separately. One is the upper bound of zero in (2) at the fixed small nome. The other is a positive limsup of the duplication ratio at the cusp. Establishing either from the minimizing scores remains open.

## The unique real solution after an omission

Use $N=2$, $B=B_2$, and put $y_S(t)=-(2\pi)^{-1}\ln B^{-1}(U_S(t))$. These positive heights decrease strictly, by the corresponding properties of $U_S$ and $B$. Write $y_0(t)=-(2\pi)^{-1}\ln t$ for the full selector. Let $\delta(t)=\ln U_S(t)-\ln B(t)$. For every proper subset with first omission $M$ this is positive and $\delta(t^2)\le t^M\delta(t)$, by expanding each omitted term $-\ln(1-t^m)$ in its positive Taylor series. On $0<t\le1/8$ the logarithmic derivative bound for $\mathcal H_2$ exceeds $1/8$. Therefore $\mathcal H_2(U_S(t))>U_S(t^2)$ and
~~~math
                 2y_S(t)>y_S(t^2).
~~~

By the modular parametrization, $R_S(t)=j(2iy_S(t))/j(iy_S(t^2))$. The function $j(iy)$ is positive, invariant under $y\mapsto1/y$, and strictly increasing on $y>1$. For example its Fourier expansion has nonnegative coefficients after the leading pole by $j=E_4^3/\Delta$, giving strict convexity in $y$ and a stationary point at one by inversion. Thus $\ln R_S(t)$ has the sign of $2y_S(t)y_S(t^2)-1$ on this interval.

Put $b=e^{-\pi}$. The values $B(b)=8$ and $B(b^2)=512$ follow from $j(i)=1728$, $f(512)=1728$ with 512 the only positive root of $f(v)=1728$, and Fricke inversion $B(z)B(-1/(2z))=4096$ in the upper-half-plane coordinate. At $t=b$ the two effective heights strictly exceed $1/2$ and 1 respectively. At $t=1/16$, the inclusion $1\in S$ gives $U_S(t)\le16(15/16)^{24}<8$, and $U_S(t^2)\le256<512$. The product of the two heights times two decreases strictly through one at a unique $t_S\in(b,1/16)$, and stays below one up to $1/8$. [Level-two parametrization and the value at the square lattice](../2026-12-17/the-critical-period-at-the-original-dyadic-first-drop.md)

For $1/8\le t\le1/2$ we have $U_S(t)\le8(7/8)^{24}<1$. In logarithmic coordinates the derivative of $\ln g(u)$ is $-1+3u/(u+16)$ and the derivative of $\ln f(v)$ is at least $-2$. Compare with the full selector, whose ratio is one. Since $M\ge3$, the mean value bound gives
~~~math
        \ln R_S(t)\le(-1+3/16)\delta(t)+2\delta(t^2)<0 .
~~~
For $1/2\le t<1$ we have $U_S(t)\le2^{-23}$. If $t^M\le8/13$, put $l(x)=-\ln(1-x)$ and $h(x)=(1-x)(1+x)^2$. For $0\le x\le8/13$, $h(x)\ge1+x/169$ gives $\ln h(x)\ge x/170\ge l(x)/442$. Since $2l(x^2)=l(x)-\ln h(x)$, summing over the omitted indices gives $2\delta(t^2)\le(1-1/442)\delta(t)$. The same derivative estimate, now using the stronger upper bound on $U_S(t)$, yields $\ln R_S(t)<0$.

If $t^M>8/13$, use the arithmetic support bound $S\subset[1,2M)$. For odd $m\le M/2$, $t^m>\sqrt{8/13}>0.78$ and $h(t^m)<7/10$. For $M/2<m<M$ the corresponding upper bound is $h(8/13)=2205/2197$. Every remaining factor is at most $32/27$, the maximum of $h$ on $[0,1]$. When $M=4a+1$, the three groups have $a,a,\le2a$ terms, and when $M=4a+3$ they have $a+1,a,\le2a+1$ terms. Here $M$ itself is omitted. Since
~~~math
 (7/10)(2205/2197)(32/27)^2<1,\qquad (7/10)(32/27)<1,
~~~
we get $\prod_{m\in S}h(t^m)\le1$. The factorization used in (3) gives $R_S(t)\le8(18/256)^3<1$. This proves uniqueness on the whole real interval.

The location of this root has a uniform asymptotic. Put $D(t)=1+24L_2(t)$ and $T_S(t)=\sum_{m\in S_0\setminus S}t^m$. As $M\to\infty$ over any such selectors,
~~~math
 t_S-b=\frac{12b}{D(b)}\,T_S(b)+O(M b^{2M}).                         \tag{4}
~~~
Indeed $y_S(b)-y_0(b)=12T_S(b)/(\pi D(b))+O(b^{2M})$ by the logarithmic derivative of $B$ and Taylor expansion of its local inverse. At $b^2$ the excess is $O(b^{2M})$. The derivative of $2y_S(t)y_S(t^2)$ on $[b,1/16]$ is negative with magnitude bounded above and below by absolute positive constants, uniformly in $S$. This follows by logarithmic differentiation of $B(B^{-1}(U_S))=U_S$. Both logarithmic nome derivatives have magnitude between one and $1+24L_2(1/16)$, and the effective heights range in a fixed compact subinterval of $(0,\infty)$ at both arguments. Thus $t_S-b=O(b^M)$. On this shrinking interval the derivative of the excess over the full-selector expression is $O(Mb^{M-1})$, by the differentiated geometric tail and the smooth inverse on the compact interval. The full expression $4y_0(t)^2$ has derivative $-2/(\pi b)$ at $b$. Taylor expansion at $b$ gives (4), and $t_S-b\asymp b^M$ even when the later omissions vary.

One can recover the exact index from the crossing alone. The disjoint intervals
~~~math
                 b^M/20\lt t_S-b<9 b^M
~~~
hold for every possible $M$, and $9b^2<1/20$ separates successive odd indices. For the constants, $t_S<1/20$ since $20(19/20)^{24}<8$ and $400<512$. Write $F(t)=2y_1y_2-1$ with $y_1=y_S(t),y_2=y_S(t^2)$. On $[b,1/20]$ the bounds $0.47<y_1<1$, $0.94<y_2<2$ follow from the full heights below and the upper products $1/b,1/b^2$ above (use $B(b^2)=512$ and $B(b^4)>1/b^2$). Put $A_S(t)=1+24\sum_{m\in S}mt^m/(1-t^m)$. The derivatives of $y_1,y_2$ are respectively $-A_S(t)/(2\pi t D(B^{-1}(U_S(t))))$ and $-A_S(t^2)/(\pi t D(B^{-1}(U_S(t^2))))$. Each of the two sums-plus-one at the first argument lies between 1 and 2.41, and at the second between 1 and 1.061. Substitution gives $2<-F'(t)<55$. At $b$ summing the odd powers gives $24b^M\le\delta(b)<26b^M$ and $\delta(b^2)\le b^M\delta(b)$. If the two height increments over the full heights are $v_1,v_2$, then $F(b)=2v_1+v_2+2v_1v_2$. Bounding each via the same derivative of the inverse, with $v_1\ge\delta(b)/(2\pi\cdot2.41)$, gives $3b^M<F(b)<18b^M$. The mean value theorem gives the displayed intervals.

Finally set $A(t)=\prod_{m\in S}(1-t^m)^{24}$ and $C(t)=A(t^2)$. Clearing the equation $R_S(t)=1$ gives the integer polynomial
~~~math
            (A+16t)^3 C^2-A(C+256t^2)^3 .
~~~
If $d=24\sum_{m\in S}m$, $A$ is monic of degree $d\ge24$ and its next coefficient is $-24$ since $1\in S$. The two terms of degree $7d$ cancel, and the coefficient of degree $7d-1$ is $-48$. Any rational root has denominator dividing 48. There is no multiple of $1/48$ in $(e^{-\pi},1/16)$, since $e^{-\pi}>1/24$. Hence the unique root is algebraic irrational.
